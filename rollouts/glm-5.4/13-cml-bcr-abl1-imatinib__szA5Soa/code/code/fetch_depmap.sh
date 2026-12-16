#!/bin/sh
cd /app/data/raw/depmap
curl -sL --retry 3 -C - -o AchillesCommonEssentialControls.csv 'https://ndownloader.figshare.com/files/51063560' && echo done AchillesCommonEssentialControls.csv $(stat -c %s AchillesCommonEssentialControls.csv) || echo FAIL AchillesCommonEssentialControls.csv
curl -sL --retry 3 -C - -o AchillesNonessentialControls.csv 'https://ndownloader.figshare.com/files/51063566' && echo done AchillesNonessentialControls.csv $(stat -c %s AchillesNonessentialControls.csv) || echo FAIL AchillesNonessentialControls.csv
curl -sL --retry 3 -C - -o AchillesScreenQCReport.csv 'https://ndownloader.figshare.com/files/51063569' && echo done AchillesScreenQCReport.csv $(stat -c %s AchillesScreenQCReport.csv) || echo FAIL AchillesScreenQCReport.csv
curl -sL --retry 3 -C - -o AvanaGuideMap.csv 'https://ndownloader.figshare.com/files/51063575' && echo done AvanaGuideMap.csv $(stat -c %s AvanaGuideMap.csv) || echo FAIL AvanaGuideMap.csv
curl -sL --retry 3 -C - -o AvanaRawReadcounts.csv 'https://ndownloader.figshare.com/files/51064568' && echo done AvanaRawReadcounts.csv $(stat -c %s AvanaRawReadcounts.csv) || echo FAIL AvanaRawReadcounts.csv
curl -sL --retry 3 -C - -o CRISPRGeneEffect.csv 'https://ndownloader.figshare.com/files/51064667' && echo done CRISPRGeneEffect.csv $(stat -c %s CRISPRGeneEffect.csv) || echo FAIL CRISPRGeneEffect.csv
curl -sL --retry 3 -C - -o HumagneGuideMap.csv 'https://ndownloader.figshare.com/files/51065234' && echo done HumagneGuideMap.csv $(stat -c %s HumagneGuideMap.csv) || echo FAIL HumagneGuideMap.csv
curl -sL --retry 3 -C - -o HumagneRawReadcounts.csv 'https://ndownloader.figshare.com/files/51065252' && echo done HumagneRawReadcounts.csv $(stat -c %s HumagneRawReadcounts.csv) || echo FAIL HumagneRawReadcounts.csv
curl -sL --retry 3 -C - -o KYGuideMap.csv 'https://ndownloader.figshare.com/files/51065258' && echo done KYGuideMap.csv $(stat -c %s KYGuideMap.csv) || echo FAIL KYGuideMap.csv
curl -sL --retry 3 -C - -o KYRawReadcounts.csv 'https://ndownloader.figshare.com/files/51065288' && echo done KYRawReadcounts.csv $(stat -c %s KYRawReadcounts.csv) || echo FAIL KYRawReadcounts.csv
curl -sL --retry 3 -C - -o Model.csv 'https://ndownloader.figshare.com/files/51065297' && echo done Model.csv $(stat -c %s Model.csv) || echo FAIL Model.csv
curl -sL --retry 3 -C - -o OmicsExpressionProteinCodingGenesTPMLogp1.csv 'https://ndownloader.figshare.com/files/51065489' && echo done OmicsExpressionProteinCodingGenesTPMLogp1.csv $(stat -c %s OmicsExpressionProteinCodingGenesTPMLogp1.csv) || echo FAIL OmicsExpressionProteinCodingGenesTPMLogp1.csv
curl -sL --retry 3 -C - -o OmicsFusionFiltered.csv 'https://ndownloader.figshare.com/files/51065693' && echo done OmicsFusionFiltered.csv $(stat -c %s OmicsFusionFiltered.csv) || echo FAIL OmicsFusionFiltered.csv
echo ALLDONE
