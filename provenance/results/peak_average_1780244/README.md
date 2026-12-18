Grammar 1780244 tested plane expansion with eight fixed time steps to t=0.04.
For u=x initially, the initial central mean energy includes dx²/24.
Its exact value at t is 1e-4/(1+t)^(5/3) + dx²/[24(1+t)^3].
At dx=1/256 both modes give a central total energy error of 4.26e-8
(0.045 percent). The limiter is inactive there. Mode 0 counts candidate
faces but bypasses the correction. This test does not measure thermal
accuracy in self-gravitating gas.
