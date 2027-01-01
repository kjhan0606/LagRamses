"""Small controls for reading passive-scalar changes from stellar feedback logs."""
import struct
import unittest
from g451_return_mask import deposits, exact_rows, summary


def local(fraction=.55, gain=.1, owner=1):
    a = [1.] + [0.]*16 + [7/128, fraction]
    d = [gain] + [0.]*18
    c = [x+y for x,y in zip(a,d)]
    raw = struct.pack(">59d", .01, 2., *a,*d,*c).hex()
    words = " ".join(raw[j:j+16] for j in range(0,len(raw),16))
    return f"RAR_RETURN_ROW_V1 1 94 197 34 {words}\nRAR_MPI_SSP_ID_V1 1 7 6 34 94 197 {owner} 198"


class ReturnTests(unittest.TestCase):
    def test_cut_is_strict(self):
        event, = exact_rows(local(), 1)
        self.assertTrue(event["drops_below_cut"])
        self.assertEqual(event["mask_after"],.5)
        self.assertAlmostEqual(event["level_after"],7/1.1)
        self.assertAlmostEqual(event["returned_code_mass"],.001)
        event, = exact_rows(local(.5), 1)
        self.assertFalse(event["drops_below_cut"])

    def test_virtual(self):
        with self.assertRaisesRegex(ValueError,"virtual"):
            list(exact_rows(local(owner=2),1))

    def test_invalid_row(self):
        with self.assertRaises(ValueError):
            list(exact_rows(local()+ "\n" + local(),1))
        with self.assertRaises(ValueError):
            list(exact_rows(local(1.1),1))

    def test_both_layouts(self):
        for n in (18,19):
            header = "RAR_STELLAR_COMMIT_V1 1 4 2 3 0 1 0.125 10 1 1\n"
            gas = "0.125 " + "0 "*16 + ("0.025 " if n==19 else "") + "0.0625"
            result = summary(list(deposits(header+gas,1,n)),n,1)
            self.assertEqual(result["birth_mask"]["net_per_returned_mass"],.5)
            self.assertEqual(result["returned_msun"],1.25)
            if n == 19:
                self.assertEqual(result["level_tag"]["net"],.025)
            else:
                self.assertNotIn("level_tag",result)

    def test_cancellation(self):
        row = [1.,4.,5.,6.,0.,1.,.1,1.,1.,1.,.1]+[0.]*16
        result = summary([row+[.01],row+[-.01]],18,2)
        self.assertEqual(result["birth_mask"]["net"],0.)
        self.assertEqual(result["birth_mask"]["absolute"],.02)
        self.assertEqual(result["birth_mask"]["changes"],2)

    def test_bad_debit(self):
        with self.assertRaises(ValueError):
            list(deposits("RAR_STELLAR_COMMIT_V1 1 4 2 3 0 1 1 10 1 1\n"+"0 "*18,1,18))
