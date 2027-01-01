import unittest
import numpy as np
from fiber_bundle.model import simulate_bundle, reconstruct_tree, simultaneous_waves
from fiber_bundle.theory import StrengthLaw, expected_size, extinction_probability
from fiber_bundle.diagnostics import poisson_gof, forced_root_trials


class MechanicsTests(unittest.TestCase):
    def test_ambiguous_parent(self):
        t=[2,2.3,2.4,4,12]
        b=simulate_bundle(t)
        self.assertEqual(b.sizes.tolist(),[4,1])
        a=reconstruct_tree(t,order='ascending'); d=reconstruct_tree(t,order='descending')
        self.assertEqual(a.generations.tolist(),[1,2,1]); self.assertEqual(d.generations.tolist(),[1,2,1])
        self.assertEqual(next(n.parent for n in a.nodes if n.fiber==3),2)
        self.assertEqual(next(n.parent for n in d.nodes if n.fiber==3),1)
        self.assertFalse(a.terminal)

    def test_all_records_match_mechanical_waves(self):
        rng=np.random.default_rng(123)
        for law in [StrengthLaw(),StrengthLaw('weibull',2,1)]:
            for _ in range(20):
                b=simulate_bundle(law.sample(rng,50))
                self.assertEqual(int(b.sizes.sum()),50)
                self.assertTrue(np.all(np.diff(b.forces[b.starts])>0))
                self.assertAlmostEqual(b.forces[b.starts[-1]]/50,b.critical_stress)
                for i,j in zip(b.starts,b.ends):
                    waves=simultaneous_waves(b.strengths,int(i),presorted=True)
                    for o in ('ascending','descending'):
                        tr=reconstruct_tree(b.strengths,int(i),order=o,presorted=True)
                        self.assertEqual(tr.size,j-i)
                        np.testing.assert_array_equal(tr.generations,waves)
                        by_id={n.fiber:n for n in tr.nodes}
                        self.assertEqual(len(by_id),tr.size)
                        self.assertEqual(sum(len(n.children) for n in tr.nodes),tr.size-1)
                        self.assertIsNone(tr.nodes[0].parent)
                        self.assertEqual(tr.terminal,j==len(b.strengths))
                        for n in tr.nodes[1:]: self.assertEqual(n.generation,by_id[n.parent].generation+1)

    def test_exact_ties(self):
        t=[1,1,2,4]; b=simulate_bundle(t)
        self.assertEqual(b.sizes.tolist(),[4])
        self.assertEqual(reconstruct_tree(t).size,4)
        self.assertEqual(reconstruct_tree([3]).size,1)

    def test_invalid(self):
        for t in [[],[0,1],[np.inf,1],[-1]]:
            with self.assertRaises(ValueError): simulate_bundle(t)


class TheoryTests(unittest.TestCase):
    def test_uniform_and_weibull(self):
        u=StrengthLaw(); self.assertEqual(u.critical(),(.5,.25)); self.assertAlmostEqual(u.mu(.4),2/3); self.assertAlmostEqual(expected_size(u.mu(.4)),3.)
        for k in [1.5,2,5]:
            law=StrengthLaw('weibull',k,1.7); x,s=law.critical()
            self.assertAlmostEqual(law.mu(x),1.)
            self.assertAlmostEqual(law.mu(x),x*law.pdf(x)/law.survival(x))
            self.assertGreater(s,law.capacity(.9*x)); self.assertGreater(s,law.capacity(1.1*x))
            draws=law.conditional_sample(np.random.default_rng(12),x,10000)
            self.assertTrue(np.all(draws>x))
        self.assertTrue(np.isinf(expected_size(1)))

    def test_extinction(self):
        for m in [0,.5,1]: self.assertEqual(extinction_probability(m),1.)
        for m in [1.01,1.5,3]:
            q=extinction_probability(m); self.assertLess(q,1); self.assertAlmostEqual(q,np.exp(m*(q-1)))

    def test_conditional_root_mean(self):
        law=StrengthLaw(); x=.4; n=101
        p=law.conditional_failure_probability(x,x*n/(n-1))
        self.assertAlmostEqual((n-1)*p,law.mu(x))
        row,y=forced_root_trials(law,x,n,300,np.random.default_rng(91),np.random.default_rng(92))
        self.assertEqual(len(y),300)
        self.assertLess(abs(row['root_mean']-law.mu(x)),.25)

    def test_pooled_gof(self):
        y=np.random.default_rng(4).poisson(.67,5000)
        s,p,df=poisson_gof(y,.67)
        self.assertTrue(0<=p<=1); self.assertGreaterEqual(df,1); self.assertGreaterEqual(s,0)


if __name__=='__main__': unittest.main()
