"""Small regression tests for geographical weights and fail-closed verification."""
import unittest
import numpy as np
import pandas as pd
from preference_helpers import transect_preference
from verify_tests import compare

class GeographyTests(unittest.TestCase):
    def setUp(self):
        self.d = pd.DataFrame({'site':[1,1,1,2], 'trip':['a','a','b','a'], 'transect_km':[0,0,0,100]})
        self.x = np.array([[1.,0.],[1.,0.],[10.,0.],[1.,0.]])
    def test_visit_weights_change_geographical_estimate(self):
        a, n = transect_preference(self.x,self.x>0,self.d,[1,2])
        b, _ = transect_preference(self.x,self.x>0,self.d,[1,2],True)
        self.assertAlmostEqual(a[0],20.)
        self.assertAlmostEqual(b[0],100/6.5)
        self.assertEqual(list(n),[2,0]); self.assertTrue(np.isnan(a[1]))
    def test_library_selection_and_repeated_sites(self):
        a, n = transect_preference(self.x,self.x>0,self.d.iloc[[0,3]],[1,2,2])
        self.assertAlmostEqual(a[0],200/3); self.assertEqual(n[0],3)
    def test_signed_log_weights_rejected(self):
        with self.assertRaises(ValueError):
            transect_preference(-self.x,self.x>0,self.d,[1,2])

class VerificationTests(unittest.TestCase):
    def setUp(self):
        self.table=pd.DataFrame({'q_RS':[.01,.2,np.nan],'t_RS':[2.,1.,np.nan]},index=['a','b','c'])
    def test_missing_family_rejected(self):
        with self.assertRaises(ValueError): compare(self.table,self.table.iloc[:2],'fixture')
    def test_nan_replacement_rejected(self):
        with self.assertRaises(ValueError): compare(self.table,self.table.fillna(0),'fixture')
    def test_same_count_different_calls_rejected(self):
        other=self.table.copy(); other['q_RS']=[.2,.01,np.nan]
        with self.assertRaises(ValueError): compare(self.table,other,'fixture')
    def test_stored_precision_allowed(self):
        other=self.table.copy(); other.loc['a','t_RS']+=.00002
        compare(self.table,other,'fixture')

if __name__=='__main__': unittest.main()
