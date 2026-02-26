#!/bin/bash
# run_lambda.sh
#
# i wrote this script myself. the key idea is that MOI is just a
# molecular species in the .in file (line 3), and all i need to do
# is change its initial quantity. the sed command swaps the MOI line.

NUM_TRIALS=500

echo "EE 5393 HW1"
echo " MOI = 1..10, ${NUM_TRIALS} trials each"
echo ""
echo "MOI | stealth (cI2>=145) | hijack (Cro2>=55)"
echo "----|--------------------|-----------------"

for MOI in 1 2 3 4 5 6 7 8 9 10; do

    # create a modified .in file with the new MOI value
    sed "s/^MOI [0-9]* N/MOI ${MOI} N/" lambda.in > lambda_moi${MOI}.in

    # run aleae with this modified input
    RESULT=$(./aleae lambda_moi${MOI}.in lambda.r ${NUM_TRIALS} -1 0 2>&1)
    # extract stealth and hijack percentages from output
    STEALTH=$(echo "$RESULT" | grep "cI2 >= 145" | awk '{print $NF}')
    HIJACK=$(echo "$RESULT" | grep "Cro2 >= 55" | awk '{print $NF}')

    echo " ${MOI}  |    ${STEALTH}    |    ${HIJACK}"

    # clean up the temporary .in file
    rm -f lambda_moi${MOI}.in

done

echo ""
