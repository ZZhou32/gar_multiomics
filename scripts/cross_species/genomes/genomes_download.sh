#!/bin/bash
set -euo pipefail

# ============================================================
# Download Ensembl old-release genomes
# May 2024 archive = Ensembl release 112
# Species:
#   medaka      = Oryzias latipes
#   zebrafish   = Danio rerio
#   spotted gar = Lepisosteus oculatus
# ============================================================

RELEASE=112
BASE="https://ftp.ensembl.org/pub/release-${RELEASE}"

OUTDIR="/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/genomes"
mkdir -p "$OUTDIR"

declare -A SPECIES=(
  ["medaka"]="oryzias_latipes"
  ["zebrafish"]="danio_rerio"
  ["spotted_gar"]="lepisosteus_oculatus"
)

for COMMON in medaka zebrafish spotted_gar; do
    SP="${SPECIES[$COMMON]}"
    SDIR="${OUTDIR}/${COMMON}_${SP}"
    mkdir -p "$SDIR"/{dna,gtf,gff3}

    echo "============================================================"
    echo "[INFO] Downloading ${COMMON} (${SP}) from Ensembl release ${RELEASE}"
    echo "[INFO] Output: ${SDIR}"
    echo "============================================================"

    # ----------------------------
    # Genome FASTA
    # Prefer primary_assembly if available; also grab toplevel as fallback.
    # ----------------------------
    wget -c -r -np -nd \
        -A "CHECKSUMS,README,*.dna.primary_assembly.fa.gz,*.dna.toplevel.fa.gz" \
        -P "${SDIR}/dna" \
        "${BASE}/fasta/${SP}/dna/"

    # ----------------------------
    # Gene annotation: GTF
    # ----------------------------
    wget -c -r -np -nd \
        -A "CHECKSUMS,README,*.${RELEASE}.gtf.gz" \
        -P "${SDIR}/gtf" \
        "${BASE}/gtf/${SP}/"

    # ----------------------------
    # Gene annotation: GFF3
    # ----------------------------
    wget -c -r -np -nd \
        -A "CHECKSUMS,README,*.${RELEASE}.gff3.gz" \
        -P "${SDIR}/gff3" \
        "${BASE}/gff3/${SP}/"

    # ----------------------------
    # Make convenient symlink to chosen genome FASTA
    # ----------------------------
    cd "${SDIR}/dna"

    GENOME_FASTA=""
    if ls *.dna.primary_assembly.fa.gz >/dev/null 2>&1; then
        GENOME_FASTA=$(ls *.dna.primary_assembly.fa.gz | head -n 1)
    elif ls *.dna.toplevel.fa.gz >/dev/null 2>&1; then
        GENOME_FASTA=$(ls *.dna.toplevel.fa.gz | head -n 1)
    else
        echo "[ERROR] No genome FASTA found for ${COMMON} (${SP})"
        exit 1
    fi

    ln -sf "${GENOME_FASTA}" "../${COMMON}.Ensembl${RELEASE}.genome.fa.gz"

    echo "[DONE] ${COMMON}"
    echo "       Genome: ${SDIR}/${COMMON}.Ensembl${RELEASE}.genome.fa.gz"
    echo
done

echo "============================================================"
echo "[DONE] All Ensembl release ${RELEASE} downloads finished."
echo "Output directory:"
echo "  ${OUTDIR}"
echo "============================================================"