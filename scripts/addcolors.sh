#!/bin/bash

FILE1=$1

cat ${1} | awk -v OFS="\t" '{if($1 ~/B73/) print $1,"191,144,0"; else if($1 ~/B97|Ky21|M162W|Oh|Ms71/)print $1,"53,108,247"; else if($1 ~/CML|Ki|NC|Tzi8/)print $1,"93,170,60"; else if ($1 ~/Il14H|P39/)print $1,"242,146,81"; else if($1 ~/HP301/)print $1,"243,149,232"; else if ($1 ~/Mo18W|M37W|Tx303/)print $1,"153,153,153"; else if($1 ~/CDS/)print $1,"191,144,0"; else if($1 ~/UTR/)print $1,"12,63,77"; else if($1 ~/ALT=G/)print $1,"180,114,4"; else if($1 ~/ALT=A/)print $1,"2,161,36"; else if($1 ~/ALT=T/)print $1,"247,3,3"; else if($1 ~/ALT=T/)print $1,"5,95,247"}' > ${1}_colors
