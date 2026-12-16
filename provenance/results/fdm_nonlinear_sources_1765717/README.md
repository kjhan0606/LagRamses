# Source contributions to the generated FDM force

Grammar 1765717 verified the input manifest from 1765652 and read its
existing snapshots. It wrote no new snapshots. Separate Poisson
reconstructions use gas density and FDM wave density from the same
epochs and the same discrete force operator. The source contributions
are evaluated during a coupled gas and wave history and show how the
saved density fields contribute to the measured force.

| Generated force diagnostic | 64³ | 128³ |
| --- | ---: | ---: |
| Gas norm divided by total norm | 0.131324 | 0.122062 |
| Wave norm divided by total norm | 0.869224 | 0.877994 |
| Gas–wave cross term divided by total squared norm | 0.227204 | 0.214227 |
| Relative closure of gas plus wave | 3.77e-12 | 1.01e-12 |

The wave dominates the harmonic amplitude and adds constructively
to the gas force. The positive cross term supplies 21.42 per cent
of the total squared norm at 128³. The row of gas norms and the row
of wave norms are amplitudes. The squared amplitudes and the cross
term add to one. Between 64³ and 128³ the relative differences
normalized by the respective 128³ norms are 7.74 per cent for the
total, 2.41 per cent for the gas, and 8.98 per cent for the wave.
The [verified result](sources.json) measures the sensitivity to
resolution for this periodic fixture.
