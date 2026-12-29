from itertools import product
import unittest

import numpy as np

import residual_logic as reason
from test_proposals import design


class Residuals(unittest.TestCase):
    def test_partial_families(self):
        d = design([0,1,2],[0,0,0],[0,3],[1,2])
        solution = reason.assignment.prepare(d,"linked")[0]
        levels = reason.split_levels(*d.guide)
        self.assertEqual(levels[0,1],3)
        self.assertEqual(levels[1,2],4)
        for bits in product((0,1),repeat=3):
            correct = not (bits[0] and bits[1]!=bits[2])
            self.assertEqual(correct,reason.compatible(d.sp,d.guide,levels,solution,np.asarray(bits,bool)))

    def test_truth_compatibility(self):
        d = design([0,0,1,2],[0,0,0,0],[0,3],[1,2])
        block = reason.assignment.prepare(d,"linked")[0]
        levels = reason.split_levels(*d.guide)
        vectors = np.array(list(product([False,True],repeat=len(block.x))))
        for target in vectors:
            test = reason.compatible(d.sp,d.guide,levels,block,target)
            # Brute force the independent witness checker over all root partitions.
            possible = False
            events = np.where(target,levels[d.sp[block.x],d.sp[block.y]],-1)
            for roots in product(range(4),repeat=4):
                try:
                    reason.ancestry.witness(d.sp,d.guide,block.x,block.y,events,roots)
                except ValueError:
                    continue
                possible = True
                break
            self.assertEqual(test,possible)

    def test_reason(self):
        prior = np.array([1,1,0,0,1,1,0],bool)
        changed = np.array([0,1,0,0,0,0,0],bool)
        result = np.array([1,1,0,0,1,1,0],bool)
        truth = np.array([0,0,1,1,0,1,1],bool)
        target = truth.copy()
        target[0] = True
        label,_ = reason.causes(prior,changed,truth,target,result,
             np.array([.91,.1,.9,.6,.9,.5,.5]),dict(t=.5,b=.3))
        np.testing.assert_array_equal(label,[0,1,2,3,4,-1,4])

    def test_order(self):
        d = design([0,1,2],[0,0,0],[0,3],[1,2])
        target = np.ones(3,bool)
        after = np.zeros(3,bool)
        for weight,index in [(1,0),(0,1),(-1,2)]:
            tags,summary = reason.objective(d,target,after,np.full(3,weight,np.int64))
            self.assertTrue(np.all(tags==index))
            np.testing.assert_array_equal(summary[index],[1,1,3])
        target[2] = False
        tags,summary = reason.objective(d,target,after,np.ones(3,np.int64))
        self.assertTrue(np.all(tags==3))
        np.testing.assert_array_equal(summary[3],[1,1,2])
