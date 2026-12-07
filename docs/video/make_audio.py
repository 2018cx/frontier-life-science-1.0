#!/usr/bin/env python3
"""
Assemble the score, narration and final mix for the Frontier Life Science
Bench code-rendered film.  Everything is synthesized locally; no external
music or voice service is used.
"""

from __future__ import annotations

import math
import os
import subprocess
import wave

import numpy as np

SR = 48000
DUR = 82.0
N = int(SR * DUR)
ROOT = os.path.dirname(os.path.abspath(__file__))
VO_DIR = os.environ.get("VO_DIR", os.path.join(ROOT, "audio", "vo", "reed"))
MIX_NAME = os.environ.get("MIX_NAME", "final_mix")
OUT_DIR = os.path.join(ROOT, "audio")
os.makedirs(OUT_DIR, exist_ok=True)

VO_TIMES = [
    1.0, 7.5, 11.9, 17.5, 22.4, 25.0, 31.4, 33.2, 36.6,
    43.5, 46.3, 51.6, 57.4, 60.0, 61.9, 66.5, 72.6, 74.4,
]


def smoothstep(a: float, b: float, x: np.ndarray | float) -> np.ndarray:
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def env_ad(n: int, attack: float, release: float) -> np.ndarray:
    a = max(1, int(attack * SR))
    r = max(1, int(release * SR))
    e = np.ones(n, dtype=np.float32)
    if a < n:
        e[:a] = np.linspace(0.0, 1.0, a, dtype=np.float32) ** 1.6
    if r < n:
        e[-r:] = np.linspace(1.0, 0.0, r, dtype=np.float32) ** 1.4
    return e


def one_pole_lp(x: np.ndarray, cutoff: float) -> np.ndarray:
    a = math.exp(-2.0 * math.pi * cutoff / SR)
    y = np.empty_like(x)
    acc = 0.0
    for i in range(len(x)):
        acc = (1.0 - a) * float(x[i]) + a * acc
        y[i] = acc
    return y


def note(freq: float, n: int, amp: float = 1.0, detune: float = 0.0) -> np.ndarray:
    t = np.arange(n, dtype=np.float32) / SR
    phase = np.random.uniform(0, 2 * math.pi)
    x = (
        np.sin(2 * math.pi * freq * t + phase)
        + 0.28 * np.sin(2 * math.pi * 2 * freq * t + phase * 1.7)
        + 0.12 * np.sin(2 * math.pi * 3 * freq * t + phase * 0.6)
    )
    if detune:
        x += 0.5 * np.sin(2 * math.pi * (freq + detune) * t + phase * 0.3)
    return (amp * x).astype(np.float32)


def add(buf: np.ndarray, sig: np.ndarray, at: float, gain: float = 1.0, pan: float = 0.0) -> None:
    start = int(at * SR)
    if start >= len(buf):
        return
    end = min(len(buf), start + len(sig))
    seg = sig[: end - start] * gain
    # Equal-power-ish pan; pan in [-1, 1]
    l = math.sqrt(max(0.0, 0.5 * (1.0 - pan)))
    r = math.sqrt(max(0.0, 0.5 * (1.0 + pan)))
    buf[start:end, 0] += seg * l
    buf[start:end, 1] += seg * r


def build_pad() -> np.ndarray:
    # D minor, Bb major, F major, C major; 8 s each, overlapping 2 s.
    chords = [
        [73.42, 110.00, 146.83, 174.61],   # Dm
        [58.27, 87.31, 116.54, 146.83],    # Bb
        [87.31, 130.81, 174.61, 220.00],   # F
        [65.41, 98.00, 130.81, 164.81],    # C
    ]
    buf = np.zeros((N, 2), dtype=np.float32)
    step = 8.0
    for start in np.arange(0, DUR + step, step):
        idx = int(round(start / step)) % 4
        n = int((step + 2.0) * SR)
        e = env_ad(n, 2.2, 2.8)
        for j, f in enumerate(chords[idx]):
            sig = note(f * (1.0 + 0.0008 * (j - 1.5)), n, amp=0.12 / (1 + j * 0.15), detune=0.11)
            sig *= e
            add(buf, sig, start, gain=1.0, pan=(-0.25 + 0.16 * j))
    return buf


def build_sub() -> np.ndarray:
    t = np.arange(N, dtype=np.float32) / SR
    lfo = 0.75 + 0.25 * np.sin(2 * math.pi * 0.035 * t + 0.4)
    x = 0.055 * np.sin(2 * math.pi * 36.71 * t) * lfo
    x += 0.025 * np.sin(2 * math.pi * 73.42 * t) * (0.6 + 0.4 * np.sin(2 * math.pi * 0.021 * t))
    x = one_pole_lp(x, 120.0)
    return np.stack([x, x], axis=1).astype(np.float32)


def build_pulse() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    for at in np.arange(0.0, DUR, 2.0):
        n = int(0.38 * SR)
        t = np.arange(n, dtype=np.float32) / SR
        kick = np.sin(2 * math.pi * 54.0 * t) * np.exp(-t * 11.0)
        click = np.random.randn(n).astype(np.float32) * np.exp(-t * 60.0) * 0.12
        sig = (kick * 0.10 + click * 0.05).astype(np.float32)
        add(buf, sig, at, gain=1.0, pan=0.0)
    return buf


def build_bells() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    motif = [293.66, 349.23, 440.00, 523.25, 440.00, 349.23]
    starts = [1.8, 9.8, 17.8, 25.8, 33.8, 41.8, 49.8, 57.8, 65.8, 73.6]
    for k, at in enumerate(starts):
        f = motif[k % len(motif)]
        n = int(1.1 * SR)
        t = np.arange(n, dtype=np.float32) / SR
        sig = (
            np.sin(2 * math.pi * f * t)
            + 0.35 * np.sin(2 * math.pi * 2.01 * f * t)
            + 0.18 * np.sin(2 * math.pi * 3.02 * f * t)
        ) * np.exp(-t * 4.2)
        add(buf, sig.astype(np.float32), at, gain=0.030, pan=-0.18 if k % 2 == 0 else 0.18)
    return buf


def build_whooshes() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    rng = np.random.default_rng(21)
    for at in [6.6, 16.6, 30.6, 42.6, 56.6, 71.6]:
        n = int(0.7 * SR)
        t = np.arange(n, dtype=np.float32) / SR
        noise = rng.standard_normal(n).astype(np.float32)
        # moving-average lowpass
        k = 24
        kernel = np.ones(k, dtype=np.float32) / k
        noise = np.convolve(noise, kernel, mode="same")
        e = np.sin(np.pi * np.clip(t / 0.7, 0, 1)) ** 2
        sig = noise * e * 0.10
        add(buf, sig, at, gain=1.0, pan=-0.5 if int(at) % 2 == 0 else 0.5)
    return buf


def build_ticks() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    rng = np.random.default_rng(33)
    for at in [0.35, 7.1, 10.0, 17.1, 23.8, 31.0, 36.2, 43.0, 51.0, 57.0, 63.4, 72.0]:
        n = int(0.035 * SR)
        t = np.arange(n, dtype=np.float32) / SR
        sig = rng.standard_normal(n).astype(np.float32) * np.exp(-t * 150.0)
        sig = np.convolve(sig, np.ones(6, dtype=np.float32) / 6, mode="same")
        add(buf, sig, at, gain=0.10, pan=0.0)
    return buf


def build_chime() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    n = int(3.6 * SR)
    t = np.arange(n, dtype=np.float32) / SR
    sig = (
        np.sin(2 * math.pi * 587.33 * t) * np.exp(-t * 1.8)
        + 0.5 * np.sin(2 * math.pi * 880.00 * t) * np.exp(-t * 2.2)
        + 0.25 * np.sin(2 * math.pi * 1174.66 * t) * np.exp(-t * 2.8)
    )
    add(buf, sig.astype(np.float32), 72.2, gain=0.045, pan=0.0)
    return buf


def load_wav(path: str) -> np.ndarray:
    with wave.open(path, "rb") as w:
        ch = w.getnchannels()
        sw = w.getsampwidth()
        fr = w.getframerate()
        raw = w.readframes(w.getnframes())
    if sw != 2:
        raise ValueError(f"expected 16-bit wav: {path}")
    x = np.frombuffer(raw, dtype=np.int16).astype(np.float32) / 32768.0
    if ch > 1:
        x = x.reshape(-1, ch).mean(axis=1)
    if fr != SR:
        # simple linear resample
        old_t = np.arange(len(x)) / fr
        new_t = np.arange(int(len(x) * SR / fr)) / SR
        x = np.interp(new_t, old_t, x).astype(np.float32)
    return x


def build_voice() -> np.ndarray:
    buf = np.zeros((N, 2), dtype=np.float32)
    for i, at in enumerate(VO_TIMES, 1):
        path = os.path.join(VO_DIR, f"line_{i:02d}.wav")
        if not os.path.exists(path):
            raise FileNotFoundError(path)
        x = load_wav(path)
        # tiny fade to avoid clicks
        nf = min(int(0.012 * SR), len(x) // 2)
        if nf:
            x[:nf] *= np.linspace(0, 1, nf, dtype=np.float32)
            x[-nf:] *= np.linspace(1, 0, nf, dtype=np.float32)
        add(buf, x, at, gain=0.92, pan=0.0)
    return buf


def write_wav(path: str, x: np.ndarray) -> None:
    x = np.clip(x, -1.0, 1.0)
    pcm = (x * 32767.0).astype(np.int16)
    with wave.open(path, "wb") as w:
        w.setnchannels(2)
        w.setsampwidth(2)
        w.setframerate(SR)
        w.writeframes(pcm.tobytes())


def rms_norm(x: np.ndarray, target_db: float) -> np.ndarray:
    rms = float(np.sqrt(np.mean(x ** 2) + 1e-12))
    target = 10 ** (target_db / 20.0)
    return x * (target / rms)


def main() -> None:
    print("building pad…", flush=True)
    music = build_pad()
    print("building sub / pulse / bells / whooshes / ticks / chime…", flush=True)
    music += build_sub()
    music += build_pulse()
    music += build_bells()
    music += build_whooshes()
    music += build_ticks()
    music += build_chime()
    # Gentle low-pass and stereo width.
    music[:, 0] = one_pole_lp(music[:, 0], 4200.0)
    music[:, 1] = one_pole_lp(music[:, 1], 4200.0)
    music = rms_norm(music, -23.0)

    print("building voice…", flush=True)
    voice = build_voice()
    voice = rms_norm(voice, -16.5)

    # Duck the music under narration with a smoothed activity envelope.
    act = np.max(np.abs(voice), axis=1)
    # 20 ms smoothing
    k = int(0.02 * SR)
    act = np.convolve(act, np.ones(k, dtype=np.float32) / k, mode="same")
    duck = 1.0 - 0.34 * np.clip(act / 0.20, 0.0, 1.0)
    mix = music * duck[:, None] + voice

    # Soft clip / peak normalize.
    peak = float(np.max(np.abs(mix)))
    mix = mix / max(1e-6, peak) * 0.94
    mix = np.tanh(mix * 1.08) * 0.92

    # Match the picture: a short head fade and a 1.4 s tail fade to black.
    fade_in = int(0.35 * SR)
    mix[:fade_in] *= np.linspace(0.0, 1.0, fade_in, dtype=np.float32)[:, None]
    fade_out = int(1.4 * SR)
    mix[-fade_out:] *= (np.linspace(1.0, 0.0, fade_out, dtype=np.float32) ** 1.25)[:, None]

    write_wav(os.path.join(OUT_DIR, f"{MIX_NAME}.wav"), mix)
    if MIX_NAME == "final_mix":
        write_wav(os.path.join(OUT_DIR, "score.wav"), music)
        write_wav(os.path.join(OUT_DIR, "voice.wav"), voice)

    # Master with ffmpeg loudnorm for consistent playback.
    mastered = os.path.join(OUT_DIR, f"{MIX_NAME}_mastered.wav")
    subprocess.run(
        [
            "ffmpeg", "-y", "-hide_banner", "-loglevel", "error",
            "-i", os.path.join(OUT_DIR, f"{MIX_NAME}.wav"),
            "-af", "loudnorm=I=-16:TP=-1.5:LRA=11",
            "-ar", str(SR), "-ac", "2", mastered,
        ],
        check=True,
    )
    print(mastered)


if __name__ == "__main__":
    main()
