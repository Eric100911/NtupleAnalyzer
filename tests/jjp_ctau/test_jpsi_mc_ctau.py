import unittest
import numpy as np
from scripts.jjp_ctau.mc.jpsi import metrics,summarize_object,object_data,shape_comparison,PT_EDGES,matched_jpsi_origin
from scripts.jjp_ctau.studies.raw import order_jpsi,FIELDS

class JpsiMCCtauTest(unittest.TestCase):
    def test_common_permutation_keeps_lifetime_error_and_ties(self):
        arrays={f'Jpsi_{i}_{field}':np.array([i*10.+j,i*20.+j]) for i in (1,2) for j,field in enumerate(FIELDS)}
        arrays['Jpsi_1_pt']=np.array([5.,8.]);arrays['Jpsi_2_pt']=np.array([10.,8.])
        ordered,swaps=order_jpsi(arrays)
        self.assertEqual(swaps,1)
        for field in FIELDS:
            self.assertEqual(ordered['Jpsi_1_'+field][0],arrays['Jpsi_2_'+field][0])
            self.assertEqual(ordered['Jpsi_1_'+field][1],arrays['Jpsi_1_'+field][1])

    def test_error_and_kinematic_invalidity_do_not_cut_ctau(self):
        data={'ctau':np.array([-.2,.0,.8,np.nan]),'ctauErr':np.array([np.nan,.0,.2,.1]),
              'pt':np.array([5.,10.,20.,np.nan]),'y':np.array([0.,.8,1.6,.1]),'pull':np.array([np.nan,np.nan,4.,np.nan])}
        result,masks=summarize_object(data)
        self.assertEqual(result['inclusive']['rows'],4)
        self.assertEqual(result['inclusive']['valid_ctau'],3)
        self.assertEqual(result['inclusive']['ctau_over_ctauErr']['valid_rows'],1)
        self.assertEqual(result['kinematics']['binned_rows'],3)
        self.assertEqual(sum(mask.sum() for mask in masks.values()),3)
        self.assertEqual(result['inclusive']['views']['main']['underflow'],1)
        self.assertEqual(result['inclusive']['views']['main']['overflow'],1)

    def test_object_data_keeps_stored_ctau_and_computes_signed_y(self):
        arrays={f'Jpsi_1_{field}':np.array(value) for field,value in {
            'mass':[3.,3.],'pt':[5.,5.],'px':[3.,3.],'py':[4.,4.],'pz':[-5.,5.],
            'ctau':[-.02,.03],'ctauErr':[.01,-.01]}.items()}
        result=object_data(arrays,'Jpsi_1')
        np.testing.assert_array_equal(result['ctau'],[-.02,.03])
        self.assertAlmostEqual(result['y'][0],-result['y'][1])
        self.assertEqual(result['pull'][0],-2.)
        self.assertTrue(np.isnan(result['pull'][1]))

    def test_origin_traverses_copies_and_requires_distinct_true_muons(self):
        row={'sel_Jpsi_1_mu_1_Idx':0,'sel_Jpsi_1_mu_2_Idx':1,
             'muGenMatchIdx':[0,1],'muGenMatchSource':[1,1],
             'MC_GenPart_pdgId':[13,-13,443,443,511],
             'MC_GenPart_status':[1,1,2,2,2],
             'MC_GenPart_motherPdgId':[443,443,443,511,0],
             'MC_GenPart_motherGenIdx':[2,2,3,4,-1]}
        result=matched_jpsi_origin(row,1)
        self.assertEqual(result['retained_chain_label'],'affirmative_openbeauty')
        self.assertEqual(result['jpsi_copies_in_chain'],2)
        self.assertIsNone(result['prompt_classification'])
        row['muGenMatchIdx']=[0,0]
        self.assertEqual(matched_jpsi_origin(row,1)['status'],'same_matched_child_index')
        row['muGenMatchIdx']=[0,1]
        row['MC_GenPart_pdgId'][-1]=21;row['MC_GenPart_motherPdgId'][3]=21
        self.assertEqual(matched_jpsi_origin(row,1)['retained_chain_label'],'no_affirmative_openheavy_not_prompt')

    def test_descriptive_effects_and_low_statistics_gate(self):
        a=np.linspace(-.02,.02,500)
        b=a+.001
        result=shape_comparison(a,b)
        self.assertAlmostEqual(result['median_b_minus_a_cm'],.001)
        self.assertAlmostEqual(result['width68_b_over_a'],1.)
        self.assertEqual(shape_comparison(a[:5],b)['status'],'insufficient_for_shape_comparison')

if __name__=='__main__':unittest.main()
