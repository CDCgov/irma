#!/bin/bash

default_irma_viz=v0.2.2

version=${PINNED_VIZ:-$default_irma_viz}
archive=irma-viz-integrated-${version}.zip
url=https://github.com/CDCgov/irma-viz/releases/download/${version}/$archive

source ./.package-download.sh

cd IRMA_RES/scripts \
    && download_archive \
    && unzip -o "$archive" \
    && rm "$archive"
