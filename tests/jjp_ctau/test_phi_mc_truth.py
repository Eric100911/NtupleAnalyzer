"""Known PDG-code examples protect the limited stored-evidence predicate."""
import unittest
from scripts.jjp_ctau.mc.truth import open_heavy_hadron_code


class StoredHeavyCodeTests(unittest.TestCase):
    def test_open_hadrons_exclude_quarkonia_quarks_and_diquarks(self):
        for pdg in (431,-431,411,421,4122,-4122):
            self.assertTrue(open_heavy_hadron_code(pdg,4))
        for pdg in (521,-521,511,531,5122,-5122):
            self.assertTrue(open_heavy_hadron_code(pdg,5))
        for pdg in (0,4,-5,21,2212,443,445,10441,553,333,5401,9940003):
            self.assertFalse(open_heavy_hadron_code(pdg,4))
            self.assertFalse(open_heavy_hadron_code(pdg,5))
        self.assertTrue(open_heavy_hadron_code(541,4))
        self.assertTrue(open_heavy_hadron_code(541,5))


if __name__=='__main__':unittest.main()
