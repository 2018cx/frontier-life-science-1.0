set -o pipefail
python stream.py | gzip -dc | LC_ALL=C grep -E '^(6856|4854|5067|19691|21379|22158|28020) ' > sparse
