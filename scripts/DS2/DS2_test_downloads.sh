#!/usr/bin/env bash
# DS_code64 DS2: HTTPS HEAD connectivity tests inside WSL Ubuntu-22.04.
# No data download; only HTTP status and response time are recorded.
set -uo pipefail

echo "=== DS2 HTTPS HEAD connectivity (WSL) ==="
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ)"

urls=(
  "https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&limit=1&format=tsv"
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR154/075/SRR15446775/SRR15446775.fastq.gz"
  "https://ftp.ncbi.nlm.nih.gov/sra/"
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182100/suppl/GSE182100_RAW.tar"
  "https://gwips.ucc.ie/"
  "https://riboseqportal.biochem.ethz.ch/"
  "https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge/"
  "https://pypi.org/simple/"
)

printf '%-95s %s\n' "URL" "HTTP / TIME(s)"
printf '%-95s %s\n' "-----------------------------------------------------------------------------------------------" "-------------"

for u in "${urls[@]}"; do
  result="$(curl -sI --max-time 20 -o /dev/null -w '%{http_code} %{time_total}' "$u" 2>/dev/null || echo '000 NA')"
  code="${result%% *}"
  t="${result##* }"
  printf '%-95s HTTP=%s / %s\n' "$u" "$code" "$t"
done

echo "=== END ==="
