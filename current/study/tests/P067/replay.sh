set -eo pipefail
sha256sum -c tests/P067/locus.freeze
cd tests/P067
(cd loci && sha256sum -c slurm-17018329.out)
(cd seq && sha256sum -c slurm-17018333.out)
python3 score.py |tee score.log
python3 verify.py |tee verify.log
