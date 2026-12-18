# Optional byte-count and integrity checks for the locally saved primary inputs.
# This script uses local files only and makes no network request.
set -eu
cd "$(dirname "$0")/../.."
expected=236001280
actual=$(wc -c < data/raw/GSE145926_RAW.tar)
test "$actual" -eq "$expected"
printf 'GSE145926_RAW.tar byte_count=%s\n' "$actual"
sha256sum -c analysis/checksums.sha256
