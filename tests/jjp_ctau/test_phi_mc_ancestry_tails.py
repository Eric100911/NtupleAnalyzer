"""Focused tests for candidate-only ancestry and strict signed-tail accounting."""
import unittest
import numpy as np
from scripts.jjp_ctau.mc.ancestry import classify, describe, open_heavy_hadron_code


def event(pdg, mothers, indices):
    return {'bestCandIdx': 0, 'Phi_K_1_genMatchIdx': [0], 'Phi_K_2_genMatchIdx': [1],
            'Phi_K_1_genMatchSource': [1], 'Phi_K_2_genMatchSource': [1],
            'MC_GenPart_pdgId': pdg, 'MC_GenPart_motherPdgId': mothers,
            'MC_GenPart_motherGenIdx': indices}


class AncestryTest(unittest.TestCase):
    def test_heavy_codes_and_charge_conjugates(self):
        for heavy, accepted in [(4, (411, 421, 431, 4122, 10413)), (5, (511, 521, 531, 5122, 10513, 541))]:
            for code in accepted:
                for sign in (-1, 1): self.assertTrue(open_heavy_hadron_code(sign*code, heavy))
        for code in (0, 4, 5, 21, 443, 553, 445, 10441, 100553, 2212, 5401, 9900443):
            for heavy in (4, 5):
                for sign in (-1, 1): self.assertFalse(open_heavy_hadron_code(sign*code, heavy))

    def test_pruned_mother_marker_is_evidence(self):
        row = event([321, -321, 333], [333, 333, -431], [2, 2, -1])
        result = classify(row)
        self.assertEqual(result['category'], 'open_charm_marker_beauty_unresolved')
        self.assertEqual(result['chain_stop'], 'mother_not_retained')
        self.assertTrue(result['heavy_marker_unretained']); self.assertFalse(result['heavy_marker_retained'])

    def test_phi_copies_then_beauty(self):
        row = event([321, -321, 333, 333, 531], [333, 333, 333, 531, 0], [2, 2, 3, 4, -1])
        result = classify(row)
        self.assertEqual(result['category'], 'open_beauty_marker')
        self.assertEqual(result['phi_copy_links'], 1)
        self.assertEqual(result['chain_pdgs'], [333, 333, 531])
        self.assertTrue(result['heavy_marker_retained'])

    def test_unrelated_event_beauty_not_candidate_ancestry(self):
        result = classify(event([321, -321, 333, 511], [333, 333, 2212, 0], [2, 2, -1, -1]))
        self.assertEqual(result['category'], 'no_open_heavy_marker_not_prompt')

    def test_cycle_and_malformed_match_preserve_rows(self):
        row = event([321, -321, 333, 333], [333, 333, 333, 333], [2, 2, 3, 2])
        self.assertEqual(classify(row)['chain_stop'], 'cycle')
        row['Phi_K_2_genMatchIdx'] = [0]
        self.assertEqual(classify(row)['category'], 'unavailable_or_unmatched')
        self.assertEqual(classify({})['match_reason'], 'missing_truth_fields')
        row = event([321, -321, 333], [333, 333, 333], [2, 2, 999])
        self.assertEqual(classify(row)['chain_stop'], 'index_out_of_range')

    def test_tail_boundaries_and_error_not_selection(self):
        x = [-.10001, -.1, -.05001, -.05, 0., .05, .05001, .1, .10001, np.nan, -999.]
        result = describe(x, [np.nan]*len(x))
        self.assertEqual(result['rows'], 11); self.assertEqual(result['valid_ctau'], 9)
        self.assertEqual(result['tails']['0.05']['negative'], 3)
        self.assertEqual(result['tails']['0.05']['positive'], 3)
        self.assertEqual(result['tails']['0.1']['absolute'], 2)
        self.assertEqual(result['tails']['0.1']['within_inclusive'], 7)
        self.assertEqual(result['error_valid_positive'], 0)
        self.assertEqual(result['ctau_nonfinite'], 1); self.assertEqual(result['ctau_sentinel'], 1)


if __name__ == '__main__': unittest.main()
