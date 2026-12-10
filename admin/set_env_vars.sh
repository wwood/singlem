#!/usr/bin/env bash

SINGLEM_METAPACKAGE_PATH_RELATIVE="db/S7.5.1.GTDB_r232.metapackage_20260805.smpkg.zb"
LYREBIRD_METAPACKAGE_PATH_RELATIVE="db/lyrebird_v0.4.0_phrog4.1_weebill_20261130.smpkg.zb"
GTDBTK_DATA_PATH_RELATIVE="db/release232"

# For each of the above variables, check if the file exists in the relative path
# and if it does, set the corresponding environment variable to the absolute path.
for var in SINGLEM_METAPACKAGE_PATH \
           LYREBIRD_METAPACKAGE_PATH \
           GTDBTK_DATA_PATH; do
    relative_path="${var}_RELATIVE"
    abspath="${PIXI_PROJECT_ROOT}/${!relative_path}"
    if [[ -e "${abspath}" ]]; then
        export "$var"="${abspath}"
    else
        echo "File $(basename "${!relative_path}") not found in db/" >&2
    fi
done
