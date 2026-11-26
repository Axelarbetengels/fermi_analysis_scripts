#!/bin/bash

for dir in */; do

    source="${dir%/}"

    echo "Creating source model for ${source}..."

    python ../utils/source_model/make4FGLxml.py \
        ../utils/source_model/gll_psc_v35.fit \
        -o "source_model_${source}.xml" \
        "${source}/Data/"*PH00.fits \
        -r 7 \
        -R 20 \
        -ER 5 \
        -v True \
    	-e /remote/ceph/user/a/aarbet/fermi_analysis/XJET/utils/source_model/Extended_14years/Templates
    
    rm *.reg 
    mkdir ${source}/source_model/
    mv source_model_${source}.xml ${source}/source_model/
    if [ $? -ne 0 ]; then
        echo "ERROR processing ${source}"
    else
        echo "Finished ${source}"
    fi

done
