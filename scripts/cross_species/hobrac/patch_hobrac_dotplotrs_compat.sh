#!/bin/bash
set -euo pipefail

PROJECT="/mnt/research/FishEvoDevoGeno/gar_multiomics"
ENVDIR="${1:-${PROJECT}/GAR_Cross-species/hobrac/envs/hobrac}"
RULE="${ENVDIR}/lib/python3.11/site-packages/hobrac/workflow/rules/jcvi.smk"

if [[ ! -s "${RULE}" ]]; then
    echo "Hobrac JCVI rule file not found: ${RULE}" >&2
    exit 1
fi

if grep -q '# hobrac-compat-patched: dotplotrs legacy CLI' "${RULE}"; then
    echo "Hobrac dotplotrs compatibility patch is already applied."
    exit 0
fi

backup="${RULE}.pre_dotplotrs_compat"
if [[ ! -s "${backup}" ]]; then
    cp "${RULE}" "${backup}"
fi

perl -0pi -e 's@dotplotrs -p \{input\.busco_dir\}/aln_busco\.paf -o \$out \\\n\s+--colors \$id2hex \\\n\s+--query-order \$assembly_order \\\n\s+--target-order \$ref_order \\\n\s+--theme \$theme \\\n\s+--line-thickness 11 \\\n\s+--font-size 30 \\\n\s+\$hide_flag@# hobrac-compat-patched: dotplotrs legacy CLI\n            dotplotrs -p {input.busco_dir}/aln_busco.paf -o $out@' "${RULE}"

if ! grep -q '# hobrac-compat-patched: dotplotrs legacy CLI' "${RULE}"; then
    echo "Failed to apply Hobrac dotplotrs compatibility patch." >&2
    exit 1
fi

echo "Applied Hobrac dotplotrs compatibility patch:"
echo "  ${RULE}"
