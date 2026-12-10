#!/bin/bash
# Same tool versions as the M5 fingerprints (minimap2 2.31-r1302, samtools 1.22.1, sra-tools 3.4.1); env at /content/env.
set -e
[ -x /content/env/bin/minimap2 ] && exit 0
cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 >/dev/null
/content/env/bin/minimap2 --version; /content/env/bin/samtools --version | head -1; /content/env/bin/fasterq-dump --version | tail -2
