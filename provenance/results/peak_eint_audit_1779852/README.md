# Zero spatial slopes reduce the negative counts but do not cure them

Grammar 1779838 finished the solver and failed in postprocessing because
the alert filter read the level field as the stage. Audit 1779852 checked
the corrected filter on the original logs. It compared the binary and
namelist against 1779815 and verified the input manifest. Only slope_type
changed from 1 to 0. See peak_eint_audit_1779825 for the control.

| Negative cells after reverse exchange | First step | Second step |
|---|---:|---:|
| Minmod | 73,232 | 534,095 |
| Zero slopes | 9,433 | 105,198 |

Both runs started each step with positive internal energy in all 256³
cells. The first step isolates the effect of reconstruction. The second
also reflects the previous update and cooling. Zero slopes still permit
negative states before set_uold. Test the gravitational predictor and
its energy flux consistency before using either scheme for thermal
comparisons. No production settings changed.
