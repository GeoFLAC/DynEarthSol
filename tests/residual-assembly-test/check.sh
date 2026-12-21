#!/bin/sh
set -eu

des_test_exe=$1
"$des_test_exe"
# A run with option $1 must stop with status 54, naming element 0 and the cause $2.
expect_rejection() {
    des_rejection_log="${des_test_exe}.rejected.log"
    if "$des_test_exe" "$1" > "$des_rejection_log" 2>&1; then
        cat "$des_rejection_log"
        echo "FAIL: a rejected Mohr-Coulomb return continued successfully ($1)" >&2
        exit 1
    else
        des_rejection_status=$?
    fi
    if [ "$des_rejection_status" -ne 54 ] ||
       ! grep -q 'no admissible Mohr-Coulomb return' "$des_rejection_log" ||
       ! grep -q "First element 0: $2" "$des_rejection_log"; then
        cat "$des_rejection_log"
        echo "FAIL: expected the cause '$2', element 0 and exit status 54 ($1)" >&2
        exit 1
    fi
    echo "PASS: a rejected Mohr-Coulomb return reports its cause and exit status 54 ($1)"
}
# In 3D the pure-2D option runs the same 3D case.
for des_option in --reject-mc-return --reject-mc-return-pure-2d; do
    expect_rejection "$des_option" 'non-finite trial stress'
done
# A law that jumps up where the return lands: no increment records itself.
# --reject-evp-jump: the same law under rh_evp, where the Maxwell stress is outside too;
# --reject-evp-jump-tau=r: and under Duvaut-Lions with tau = r dt.
for des_option in --reject-mc-jump --reject-mc-cap-jump --reject-evp-jump \
    --reject-evp-jump-tau=1e-6 --reject-evp-jump-tau=1 --reject-evp-jump-tau=1e6; do
    expect_rejection "$des_option" 'no plastic increment returns the stress'
done

des_transfer_log="${des_test_exe}.rejected.log"
des_status=0
"$des_test_exe" --reject-pore-transfer > "$des_transfer_log" 2>&1 || des_status=$?
if [ "$des_status" -ne 50 ] || ! grep -q 'outside the receiving Biot porosity range at element 0' "$des_transfer_log"; then
    cat "$des_transfer_log"
    echo "FAIL: expected an inadmissible pore transfer to stop at element 0 with status 50"
    exit 1
fi
echo "PASS: the receiving host rejects an inadmissible pore volume"
