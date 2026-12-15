import unittest
from lcdm_g434_cic_audit import CHILDREN, summarize


def example():
    rows = [f"RAR_TRACE_IDS_V1 {CHILDREN}"]
    for stage in (1,2):
        for level in range(8,13):
            for rank in (1,2):
                n = {11:1,12:CHILDREN//2-1}.get(level,0)
                rows.append(f"RAR_TRACE_CIC_V1 {stage} {level-7} {level} {rank} {n+2} 1 {n} {int(level==12)}")
    return "\n".join(rows)


class Audit(unittest.TestCase):
    def test_distinguish_coarse_host_from_fallback(self):
        result = summarize(example(),2)
        for stage in ("move","sync"):
            self.assertEqual(result[stage]["traced_below_L12"],4)
            self.assertEqual(result[stage]["traced_fallback"],2)
            self.assertEqual(result[stage]["all_fallback"],10)

    def test_missing_rank_or_bad_count(self):
        for text in (example().rsplit("\n",1)[0],example().replace("2 1 0 0","2 1 0 1"),
                     example().replace(" 4 11 1 "," 4 10 1 ")):
            with self.assertRaises(ValueError):
                summarize(text,2)
