"""Synthetic assembly tests for linked-list overlap accounting."""
import unittest

from lcdm_g434_tree import census


def fixture():
    lines=[]
    # 3 L12 particles, one L11 ancestor absent locally, two L10 ancestors
    # absent. One particle on every lower level. All parents active on L9.
    for level,own,active,remote in [(13,0,0,0),(12,3,0,0),(11,1,2,1),
                                    (10,1,2,2),(9,1,5,0),(8,1,0,0)]:
        if level<13:
            lines.append(f"RAR_TRACE_CIC_V1 1 {13-level} {level} 1 {own} 0 0 0")
        for tag in ("before","after"):
            lines.append(f"RAR_G434_TREE_V1 {tag}_cooling 1 {level} {own} {active} {remote}"+" 0"*7)
    return "\n".join(lines)


class Census(unittest.TestCase):
    def test_overlap(self):
        result=census(fixture(),7,1)
        self.assertEqual((result["active_revisits"],result["reception_gaps"]),(9,3))

    def test_reject(self):
        log=fixture()
        for bad in (log.replace("1 11 1 2 1","1 11 1 2 0"),
                    log.replace("1 11 1 2 1","1 11 1 3 0",1),
                    log.replace("1 12 3 0 0 0","1 12 3 0 0 1"),
                    log.replace("1 12 1 3","1 12 1 4"),
                    log+"\n"+log.splitlines()[0],log.split("\n",1)[1]):
            with self.assertRaises(ValueError):
                census(bad,7,1)


if __name__=="__main__":
    unittest.main()
