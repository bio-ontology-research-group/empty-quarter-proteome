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

class TaxonomyTests(unittest.TestCase):
    def test_missing_orders_keep_domains_and_classes_separate(self):
        from taxonomy_helpers import family_strata
        tax = pd.DataFrame([
            ['d__Bacteria','p__Pseudomonadota','c__Gammaproteobacteria','o__','f__'],
            ['d__Archaea','p__Thermoplasmatota','c__Thermoplasmata','o__','f__'],
            ['d__Bacteria','p__Pseudomonadota','c__Gammaproteobacteria','o__Enterobacterales','f__'],
            ['d__Bacteria','p__Pseudomonadota','c__Gammaproteobacteria','o__Enterobacterales','f__Enterobacteriaceae']])
        result = family_strata(tax)
        self.assertEqual(len(set(result)),4)
        self.assertTrue(result[0].startswith('c__Gammaproteobacteria|'))
        self.assertTrue(result[1].startswith('c__Thermoplasmata|'))
        self.assertEqual(result[2], 'o__Enterobacterales|Enterobacterales')
        self.assertEqual(result[3], 'f__Enterobacteriaceae')

class AlleleIdentityTests(unittest.TestCase):
    def test_contaminant_is_removed_and_unknown_index_rejected(self):
        from allele_summary import soil_comparisons
        T=pd.DataFrame({'genome_index':[2,7],'n_pos':[100,5000]})
        M=pd.DataFrame({'genome_index':[2,7],'genome':['soil','contaminant']})
        kept=soil_comparisons(T,M,{'contaminant'})
        self.assertEqual(list(kept.genome),['soil'])
        self.assertEqual(int(kept.n_pos.sum()),100)
        with self.assertRaises(ValueError):soil_comparisons(T,M.iloc[:1],{'contaminant'})

class PublicationTests(unittest.TestCase):
    def test_domain_architectures_keep_all_names(self):
        from publication_helpers import domain_names
        self.assertEqual(domain_names('TIGR03647 TIGR03647, DUF4212 PF13937'), 'TIGR03647, DUF4212')
        self.assertEqual(domain_names('AAA PF00004, AAA_2 PF07724, TIGR00100 TIGR00100'), 'AAA, AAA_2, TIGR00100')
        self.assertEqual(domain_names('none (E<=1e-3)'), 'none (E<=1e-3)')
    def test_signed_and_decimal_claims_format_consistently(self):
        from publication_helpers import format_claim
        self.assertEqual(format_claim('fitness_carbon_brier', 0.000264), '0.000264')
        self.assertEqual(format_claim('fitness_ionic_brier', -0.000067), r'\ensuremath{-}0.000067')
        self.assertEqual(format_claim('qaidam_duf4212_diff', -0.17), r'\ensuremath{-}0.17')
        self.assertEqual(format_claim('env_ph_res_frac_pi_slope', 0.03), '0.030')
        self.assertEqual(format_claim('bench_gain_30', 10.6), '10.6')
        self.assertEqual(format_claim('bc_replicates', 0.3), '0.30')
        self.assertEqual(format_claim('qaidam_genomes', 679), '679')

if __name__=='__main__': unittest.main()
