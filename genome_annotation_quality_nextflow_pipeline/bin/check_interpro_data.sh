#!/usr/bin/env bash
#
# Check that the InterProScan data folder matches the InterProScan
# installation that will use it.
#
# InterProScan's settings file (interproscan.properties) names an exact
# version folder for each member database, e.g. data/ncbifam/18.0. Data
# downloaded for a different InterProScan release has different version
# folders, and InterProScan then fails part-way through a run. This script
# compares the two up front and explains any mismatch.
#
# Usage: check_interpro_data.sh
#   INTERPROSCAN_HOME  InterProScan install folder (default: /opt/interproscan)
#                      Its data/ sub-folder is where --interpro_data is bound.

set -euo pipefail

ipr_home="${INTERPROSCAN_HOME:-/opt/interproscan}"
props="${ipr_home}/interproscan.properties"
data="${ipr_home}/data"
version="${INTERPROSCAN_VERSION:-}"
installed="InterProScan${version:+ ${version}}"

if [ ! -f "$props" ]; then
    echo "ERROR: InterProScan settings file not found: ${props}" >&2
    exit 1
fi

if [ ! -d "$data" ] || [ -z "$(ls -A "$data" 2>/dev/null)" ]; then
    echo "ERROR: no InterProScan data found." >&2
    echo "  --interpro_data must point at the 'data' folder inside the InterProScan data download," >&2
    echo "  e.g. /path/to/interproscan-5.77-108.0/data" >&2
    exit 1
fi

# Folders the installation expects, e.g. "ncbifam/18.0", from lines such as
#   ncbifam.hmm.path=${data.directory}/ncbifam/18.0/ncbifam.hmm
mapfile -t expected < <(
    grep -oE '\$\{data\.directory\}/[A-Za-z0-9_.-]+/[0-9][A-Za-z0-9_.-]*' "$props" \
        | sed 's|^\${data\.directory}/||' \
        | sort -u
)

if [ "${#expected[@]}" -eq 0 ]; then
    echo "WARNING: could not read the expected data folders from ${props}; skipping the check." >&2
    exit 0
fi

missing=()
for rel in "${expected[@]}"; do
    [ -d "${data}/${rel}" ] || missing+=("$rel")
done

if [ "${#missing[@]}" -eq 0 ]; then
    echo "InterProScan data OK: all ${#expected[@]} member database folders expected by ${installed} were found."
    exit 0
fi

{
    echo "ERROR: the InterProScan data does not match the InterProScan in the container."
    echo
    echo "${installed} expects these member database folders, which are missing from --interpro_data:"
    for rel in "${missing[@]}"; do
        db="${rel%%/*}"
        if [ -d "${data}/${db}" ]; then
            found="$(ls "${data}/${db}" | tr '\n' ' ')"
            echo "  ${rel}    (the data has ${db}/${found% })"
        else
            echo "  ${rel}    (no ${db} folder at all)"
        fi
    done
    echo
    if [ -d "${data}/data" ]; then
        echo "It looks like --interpro_data points at the folder above 'data'; point it at the 'data' folder itself."
    else
        echo "InterProScan data is released together with a specific InterProScan version, and the two must match."
        if [ -n "$version" ]; then
            echo "Download the data for ${version}:"
            echo "  https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${version}/alt/interproscan-data-${version}.tar.gz"
        else
            echo "Download the data for the InterProScan version in the container (see the README)."
        fi
    fi
} >&2
exit 1
