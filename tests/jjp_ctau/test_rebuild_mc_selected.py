import unittest
import numpy as np
import tempfile
from pathlib import Path
import awkward as ak
import uproot
from scripts.jjp_ctau.mc.rebuild import source_file_indices,validate_output,main
class RebuildTest(unittest.TestCase):
    def test_manifest_entry_boundaries_include_empty_files(self):
        np.testing.assert_array_equal(source_file_indices(np.array([0,4,5,8]),[0,5,5,9]),[0,0,2,2])
    def test_unsafe_multithreaded_provenance_rejected(self):
        with self.assertRaises(SystemExit):
            main(['--jobs','2','--output-dir','/tmp/unused_rebuild_rejection'])

    def test_serial_variable_file_chain_external_identity(self):
        import ROOT
        ROOT.DisableImplicitMT()
        with tempfile.TemporaryDirectory() as directory:
            paths=[];expected=[]
            for index,count in enumerate((3,1,5)):
                path=Path(directory)/f'raw{index}.root';paths.append(str(path))
                values=np.arange(count,dtype=np.uint64)+index*100
                with uproot.recreate(path) as root:
                    root.mktree('X_data',{'evtNum':'uint64'}).extend({'evtNum':values})
                expected.extend(values)
            vector=ROOT.std.vector('string')()
            for path in paths:vector.push_back(path)
            rdf=ROOT.RDataFrame('X_data',vector).Define('original_entry','static_cast<ULong64_t>(rdfentry_)')
            arrays=rdf.AsNumpy(['original_entry','evtNum'])
            np.testing.assert_array_equal(arrays['evtNum'],np.asarray(expected)[arrays['original_entry']])

    def test_exact_copy_validation_including_nan_and_wrong_candidate(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'selected.root'
            data={'bestCandIdx':np.array([1,0],np.int32),'source_entry':np.array([4,7],np.uint64),'source_file_index':np.array([0,1],np.int32)}
            for obj in ('Jpsi_1','Jpsi_2','Phi'):
                for field in ('mass','pt','px','py','pz','ctau','ctauErr'):
                    name=obj+'_'+field
                    data[name]=ak.Array([[1.,2.],[float('nan'),3.]])
                    data['sel_'+name]=np.array([2.,float('nan')])
            with uproot.recreate(path) as root:root['selected']=data
            self.assertEqual(validate_output(path)['rows'],2)
            data['sel_Phi_ctau']=np.array([1.,float('nan')])
            with uproot.recreate(path) as root:root['selected']=data
            with self.assertRaisesRegex(AssertionError,'Phi_ctau'):validate_output(path)

if __name__=='__main__':unittest.main()
