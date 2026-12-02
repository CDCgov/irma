#!/bin/bash

default_irma_core=v0.12.1

version=${PINNED_CORE:-$default_irma_core}
archive=irma-core-integrated-${version}.zip
url=https://github.com/CDCgov/irma-core/releases/download/${version}/$archive

source ./.package-download.sh

cd IRMA_RES/scripts \
    && download_archive \
    && unzip -o "$archive" \
    && rm "$archive"
