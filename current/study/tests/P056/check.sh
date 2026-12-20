set -eu
zcat ../P033/PF{04239,20730}.gz >profiles
hmmpress -f profiles
python3 check.py
