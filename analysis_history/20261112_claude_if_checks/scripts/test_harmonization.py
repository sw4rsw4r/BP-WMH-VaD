"""Regression tests. Run after extraction and the IVW refit."""
import unittest

from extract_r13_and_drug import HERE, OUT, HIST, align, harmonize, np, pd


class HarmonizationTest(unittest.TestCase):
    def test_forward_strand(self):
        for a, b in [("A","T"), ("C","G"), ("G","C"), ("T","A"), ("C","T")]:
            self.assertEqual(align(.5, a, b, a, b), (.5,"same"))
            self.assertEqual(align(.5, b, a, a, b), (-.5,"flip"))
        self.assertEqual(align(.5, "G","A","C","T"), (None,"fail"))

    def test_ambiguity(self):
        iv = pd.DataFrame([dict(chrom=1,position=300,rsid="rs1",effect="A",other="T",
                              role="drug",gene="test",exposure="SBP_cis",bx=.5,bxse=.1,
                              F_exp=25,exposure_eaf=.2)])
        good = ("T","A",.01,.05,.81,"NA")
        other = ("G","A",.78,.05,.15,"rs1")
        result = harmonize("R13",iv,{(1,300):[good,other]})
        self.assertAlmostEqual(float(result.by.iloc[0]),-.01)
        self.assertAlmostEqual(float(result.aligned_eaf.iloc[0]),.19)
        with self.assertRaisesRegex(ValueError,"2 matches"):
            harmonize("R13",iv,{(1,300):[good,good]})
        with self.assertRaisesRegex(ValueError,"0 matches"):
            harmonize("R13",iv,{(1,300):[other]})
        for bad_freq in [.15,.50]:
            with self.assertRaisesRegex(ValueError,"EAF"):
                harmonize("R13",iv,{(1,300):[("T","A",.01,.05,bad_freq,"rs1")]})

    def test_archived_rows(self):
        old = pd.read_table(HERE/"archive_20261112/results/lookup_harmonized.tsv")
        updated = pd.read_table(OUT/"lookup_harmonized.tsv")
        key = ["role","gene","exposure","source","rsid"]
        d = old[key+["by","byse","align"]].merge(updated,on=key,validate="1:1",suffixes=("_old",""))
        self.assertEqual(len(d),len(old))
        recovered = d[d.by_old.isna()]
        self.assertEqual(set(recovered.rsid), {"rs2569882","rs992108547","rs35506078","rs2745599","rs698748"})
        self.assertEqual(int(recovered.raw_id.isna().sum()),3)
        self.assertEqual(recovered.loc[recovered.rsid=="rs992108547","raw_id"].item(),"rs507666")
        self.assertEqual(recovered.loc[recovered.rsid=="rs35506078","site_rows"].item(),2)
        old_matched = d[d.by_old.notna()]
        np.testing.assert_allclose(old_matched.byse_old, old_matched.byse)
        np.testing.assert_allclose(old_matched.by_old,
            np.where(old_matched.palindromic,-old_matched.by,old_matched.by),atol=1e-14)
        counts=old_matched[old_matched.palindromic].groupby("exposure").size().to_dict()
        self.assertEqual(counts,{"DBP":44,"SBP":39,"WMH":2,"SBP_cis":3})
        self.assertEqual(len(pd.read_table(OUT/"r13_unmatched.tsv")),0)

    def test_r13_wmh_agrees_with_august(self):
        historical = pd.read_table(HIST/"20260830_r13_bp_indep_wmh_vad_bryois/results/r13_lookup.tsv")
        lookup = pd.read_table(OUT/"lookup_harmonized.tsv")
        wmh = lookup[(lookup.source=="R13")&(lookup.exposure=="WMH")]
        d=wmh.merge(historical, on="rsid", validate="1:1", suffixes=("","_aug"))
        self.assertEqual(len(d),16)
        np.testing.assert_allclose(d.by,d.by_aug)
        np.testing.assert_allclose(d.byse,d.byse_aug)

    def test_refit(self):
        ivw = pd.read_table(OUT/"r13_ivw.tsv")
        lookup = pd.read_table(OUT/"lookup_harmonized.tsv")
        tw = lookup[lookup.role=="twostep"]
        self.assertEqual(tw.groupby("source").size().to_dict(),{"R13":1300,"R12":1300})
        for row in ivw.itertuples(index=False):
            d=tw[(tw.exposure==row.exposure) & (tw.source==row.outcome)]
            self.assertEqual(row.n,len(d))
            x = (d.bx/d.byse).to_numpy()/(1 if row.exposure=="WMH" else 10)
            y = (d.by/d.byse).to_numpy()
            b=np.linalg.lstsq(x[:,None],y,rcond=None)[0].item()
            se=np.sqrt(max(1,np.sum((y-b*x)**2)/(len(x)-1))/np.dot(x,x))
            np.testing.assert_allclose([row.beta,row.se,row.OR], [b,se,np.exp(b)],rtol=1e-11)
        products = pd.read_table(OUT/"r13_products.tsv")
        self.assertEqual(list(products.exposure),["DBP","SBP","PP"])
        self.assertTrue((products.n_draw==20000).all())
        np.testing.assert_allclose(products.indirect_OR, np.exp(products.a_beta*products.b_logOR))
        np.testing.assert_allclose(products.boot_lo,[1.038435,1.020190,.9981345],atol=1e-6)
        np.testing.assert_allclose(products.boot_hi,[1.197636,1.097780,1.0725541],atol=1e-6)
        self.assertTrue(pd.isna(products.proportion.iloc[-1]))
        self.assertAlmostEqual(products.proportion.iloc[0],.3344470446,places=8)


if __name__ == "__main__":
    unittest.main(verbosity=2)
