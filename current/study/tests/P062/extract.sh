#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' '$14~/K0040[45]/ || $8=="49Dr2__self_SemiBin_447_sub::49Dr2_360159_20"' | gzip > genes.gz
sha256sum sources extract.sh genes.gz
