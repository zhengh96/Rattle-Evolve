import math
import sys
import unittest

from rattle_evolve.fit_stress import check


def direct(u, *, fixed=False):
    # The added column offsets are visible on the diagonal.
    f=[row[j] for j,row in enumerate(u)]
    out=[]
    for row in u:
        b=row[0] if fixed else min(row)
        z=[c-(v-b) for c,v in zip(f,row)]
        a=[math.exp(t-max(z)) for t in z]
        out.append([x/math.fsum(a) for x in a])
    return [x+5 for x in f],out


class Stress(unittest.TestCase):
    def test_reject_lossy_nonreal_conversion(self):
        class Coercible(complex):
            def __float__(self):
                return self.real

        def nonreal(u):
            f,p = direct(u)
            p[1][1] = Coercible(p[1][1], 1)
            return f,p
        with self.assertRaises(ValueError):
            check(nonreal)

    def test_exact_comparison_before_display_rounding(self):
        def shifts(u):
            return [1.e-10, -1.e-29] + [0.]*(len(u)-2), direct(u)[1]
        self.assertEqual(check(shifts)[-1].status,'fail')
        def extreme(u):
            a=sys.float_info.max
            return [a,-a]+[0.]*(len(u)-2), direct(u)[1]
        self.assertTrue(all(r.status=='fail' for r in check(extreme)))

    def test_size_and_gauge(self):
        for n in [3,4,11,64]:
            results=check(direct,states=n)
            self.assertEqual(len(results),6)
            for r in results:
                self.assertEqual(r.status,'pass')
                self.assertLess(r.max_weight_error,2.e-15)
                self.assertEqual(r.max_contrast_error,0.)

    def test_matched_pairs(self):
        rows=check(lambda u:direct(u,fixed=True))
        self.assertEqual([r.status for r in rows],
                         ['pass','pass','pass','fail','fail','fail'])
        self.assertGreater(rows[3].max_weight_error,1.e-6)

    def test_two_outputs_checked(self):
        def lost_offsets(u):
            return [float(2**70)]*len(u),direct(u)[1]
        self.assertEqual(check(lost_offsets)[0].status,'fail')
        def broken(u):
            f,p=direct(u)
            f[-1]+=.001
            return f,p
        self.assertTrue(all(r.status=='fail' for r in check(broken)))
        def transposed(u):
            f,p=direct(u)
            return f,list(zip(*p))
        self.assertTrue(all(r.status=='fail' for r in check(transposed)))

    def test_distinguish_refusal_and_interface_errors(self):
        self.assertTrue(all(r.status=='declined' for r in check(lambda u:None)))
        for k in (True,1,2,65,4.5):
            with self.assertRaises(ValueError):
                check(direct,states=k)
        for res in (([1]*3,[[1.]*3]*2),([0,0,0],[[0.,math.nan,0.]]*3),
                    ([1,2,math.inf],[[.5]*3]*3),([1,2,3],[[0.,0.,-.1]]*3)):
            with self.assertRaises(ValueError):
                check(lambda u:res,states=3)
        with self.assertRaises(RuntimeError):
            check(lambda u:(_ for _ in ()).throw(RuntimeError("solver")))
