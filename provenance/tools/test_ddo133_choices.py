import unittest
import numpy as np
from ddo133_choices import permitted, variants


class ChoiceTest(unittest.TestCase):
    def test_selection(self):
        a = [("p3",0,"cut","natural")]
        b = a+[("p3",0,"extended","natural"),("p3",20,"cut","robust")]
        np.testing.assert_array_equal(permitted(a,b,"fixed"),[[1,0,0]])
        np.testing.assert_array_equal(permitted(a,b,"light"),[[1,1,0]])
        np.testing.assert_array_equal(permitted(a,b,"angle"),[[1,0,0]])
        np.testing.assert_array_equal(permitted(a,b,"free"),[[1,1,1]])

    def test_regression(self):
        x = np.array([.1,.3,.5,.7])
        a = variants(np.stack([x+2.,x+1.,3.*x+2.]),x)
        self.assertGreater(np.linalg.norm(a["full"][0]-a["full"][1]),1.9)
        np.testing.assert_allclose(a["normalized"][0],a["normalized"][1],atol=1.e-13)
        np.testing.assert_allclose(a["shape"],0.,atol=1.e-13)


if __name__=="__main__":
    unittest.main()
