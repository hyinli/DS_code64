#!/usr/bin/env bash
# DS_code64 DS2: download fixed reference FASTA/GTF, verify hashes, build CDS FASTA.
set -euo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
REF="$BASE/reference"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"
mkdir -p "$REF"

fetch() {
  local name="$1" url="$2" expected="$3" out="$REF/$1"
  echo "=== DOWNLOAD $name ==="
  if [[ ! -s "$out" ]]; then
    curl -fSL --retry 3 --connect-timeout 15 --max-time 3600 -o "$out" "$url"
  else
    echo "  exists, skip download: $out"
  fi
  local actual
  actual="$(sha256sum "$out" | cut -d' ' -f1)"
  echo "  size=$(stat -c%s "$out") sha256=$actual"
  if [[ -n "$expected" && "$actual" != "$expected" ]]; then
    echo "ERROR: SHA-256 mismatch for $name"; echo "  expected=$expected"; echo "  actual=$actual"; exit 1
  fi
  if [[ -z "$expected" ]]; then echo "  WARN: no DS1 expected SHA-256; recorded actual only"; fi
}

NCBI="https://ftp.ncbi.nlm.nih.gov/genomes/all"

echo "=== REFERENCE FREEZE ==="
fetch human_GRCh38p14_genomic.gtf.gz \
  "$NCBI/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz" \
  "158e532b9ee2632ee605aaac8081d85180d4933b0eff0b128a6e52dde8d6b11a"
fetch human_GRCh38p14_genomic.fna.gz \
  "$NCBI/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" \
  ""

fetch yeast_R64_genomic.gtf.gz \
  "$NCBI/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.gtf.gz" \
  "b43af4bd39ae4d53afe6addb957b448ebdcfba48dd7c18066259b3322fbc8b8c"
fetch yeast_R64_genomic.fna.gz \
  "$NCBI/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz" \
  "1ec41f951b35f2752d5065edeafe6972455609d4383fb36dae12519a60b27a73"

fetch ecoli_MG1655_genomic.gtf.gz \
  "$NCBI/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.gtf.gz" \
  "968b93d2a2b5c5cc9e776dc26306cebff50cb7f754f023311ac27fd5bb4f4b84"
fetch ecoli_MG1655_genomic.fna.gz \
  "$NCBI/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz" \
  "a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255"

echo "=== BUILD CDS FASTA ==="
for spec in human yeast ecoli; do
  case "$spec" in
    human)  gtf="$REF/human_GRCh38p14_genomic.gtf.gz";  fna="$REF/human_GRCh38p14_genomic.fna.gz";;
    yeast)  gtf="$REF/yeast_R64_genomic.gtf.gz";        fna="$REF/yeast_R64_genomic.fna.gz";;
    ecoli)  gtf="$REF/ecoli_MG1655_genomic.gtf.gz";     fna="$REF/ecoli_MG1655_genomic.fna.gz";;
  esac
  $MM run -n ds_code64 python "$SCRIPTS/DS2_build_cds.py" \
    --species "$spec" --gtf "$gtf" --fna "$fna" \
    --out-fasta "$REF/reference_${spec}_cds.fasta" \
    --out-mapping "$REF/reference_${spec}_gene_transcript_mapping.csv" \
    --out-qc "$REF/reference_${spec}_qc.md"
done

echo "=== OUTPUT HASHES ==="
: > "$REF/reference_output_sha256.tsv"
for f in "$REF"/reference_*; do
  printf '%s\t%s\n' "$(basename "$f")" "$(sha256sum "$f" | cut -d' ' -f1)" >> "$REF/reference_output_sha256.tsv"
done
cat "$REF/reference_output_sha256.tsv"
echo "OK: reference freeze complete"
