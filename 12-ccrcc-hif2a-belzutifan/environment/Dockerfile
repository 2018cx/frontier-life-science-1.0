FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
ARG DEBIAN_MIRROR=deb.debian.org
RUN sed -i "s|https\?://deb.debian.org|https://${DEBIAN_MIRROR}|g" /etc/apt/sources.list.d/debian.sources \
    && apt-get update \
    && apt-get install -y --no-install-recommends bash curl ca-certificates git nodejs npm ripgrep \
    && rm -rf /var/lib/apt/lists/*

ARG NPM_REGISTRY=https://registry.npmjs.org
RUN npm install -g --registry="${NPM_REGISTRY}" @openai/codex@0.174.0

ARG PIP_INDEX_URL=https://pypi.org/simple
RUN pip install --no-cache-dir --index-url "${PIP_INDEX_URL}" numpy==2.1.3 scipy==1.14.1 biopython==1.85

WORKDIR /app
COPY data/ /app/data/raw/
RUN (cd /app/data/raw && sha256sum -c SHA256SUMS) \
    && useradd --create-home --uid 1000 agent \
    && mkdir -p /app/proof /app/analysis \
    && chown -R agent:agent /app/proof /app/analysis

USER agent
CMD ["sleep", "infinity"]
