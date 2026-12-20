set -euo pipefail
cd "$(dirname "$0")"
PYTHONPATH=../P015/lib python3.10 atlas.py
bash search.sh
python3 verify.py
python3 review/check.py
bash diagnostic.sh
python3 mapping.py
python3 independent/count.py
sha256sum -c manifest
