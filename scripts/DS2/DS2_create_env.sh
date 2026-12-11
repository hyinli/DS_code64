#!/usr/bin/env bash
# DS_code64 DS2: create project-specific Python and R environments via micromamba.
set -euo pipefail

MM="$HOME/micromamba/bin/micromamba"
[[ -x "$MM" ]] || { echo "ERROR: micromamba not found at $MM"; exit 1; }

CH="-c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/bioconda"

echo "=== Create ds_code64 (Python toolchain) ==="
echo "Expected versions: python 3.11.x, sra-tools 3.1+, fastp 0.23+, star 2.7.11+,"
echo "                   bowtie2 2.5+, samtools 1.19+, viennarna 2.6+, pysam 0.22+, biopython 1.83+"
$MM create -y -n ds_code64 $CH \
  python=3.11 sra-tools fastp star bowtie2 samtools viennarna \
  pysam biopython pandas numpy scipy statsmodels curl
echo "OK: environment ds_code64 created"

echo "=== Create ds_code64_r (R / Bioconductor) ==="
echo "Expected versions: r-base 4.5.x, bioconductor-orfik 1.30.2"
echo "RiboWaltz is not available in TUNA bioconda; ORFik is used instead."
if $MM create -y -n ds_code64_r $CH r-base=4.5 bioconductor-orfik; then
  echo "OK: environment ds_code64_r created"
else
  echo "ERROR: environment ds_code64_r creation failed"
  exit 1
fi

echo "=== Environment list ==="
$MM env list
