#!/bin/sh
set -eu
cd /app/data
fetch() { name="$1"; id="$2"; test -s "$name" || curl -sS --fail --retry 3 --continue-at - "https://ndownloader.figshare.com/files/$id" -o "$name"; }
fetch depmap_Model.csv 46489732
fetch depmap_README.txt 46500415
fetch depmap_AchillesCommonEssentialControls.csv 46486180
fetch depmap_AchillesNonessentialControls.csv 46486201
fetch depmap_AchillesScreenQCReport.csv 46486213
fetch depmap_AvanaGuideMap.csv 46486231
fetch depmap_ScreenMap.csv 46489624
fetch depmap_OmicsSomaticMutationsMAFProfile.maf 46500373
fetch depmap_CRISPRGeneEffect.csv 46489063
fetch depmap_AvanaRawReadcounts.csv 46488025
sha256sum depmap_Model.csv depmap_README.txt depmap_AchillesCommonEssentialControls.csv depmap_AchillesNonessentialControls.csv depmap_AchillesScreenQCReport.csv depmap_AvanaGuideMap.csv depmap_ScreenMap.csv depmap_OmicsSomaticMutationsMAFProfile.maf depmap_CRISPRGeneEffect.csv depmap_AvanaRawReadcounts.csv > depmap_checksums.txt
