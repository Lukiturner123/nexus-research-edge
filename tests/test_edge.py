# Copyright (c) 2026 Younes Tajjiou
import unittest
from itertools import product
import numpy as np
from nexus_edge import NexusEdge, grid_edges
from nexus_edge.core import _norm

class TestEdge(unittest.TestCase):
    def test_graph(self):
        for d,r in [(2,11),(2,21),(3,7),(4,5)]:
            x=np.array(list(product(range(r),repeat=d)))
            a,b=grid_edges(x).T
            self.assertEqual(len(a),d*(r-1)*r**(d-1))
            self.assertTrue((abs(x[a]-x[b]).sum(axis=1)==1).all())

    def test_demo(self):
        e=NexusEdge([[i/4,j/4] for i in range(5) for j in range(5)])
        self.assertEqual(e.select([0,4,12,20,24],[-.8,-.5,-.15,.2,.5]),15)

    def test_tie(self):
        self.assertEqual(NexusEdge([[0],[.5],[1]]).select([1],[0.]),0)

    def test_missing_grid(self):
        x=[[0,0],[1,0],[1,1]]
        with self.assertRaises(ValueError):NexusEdge(x)
        self.assertEqual(NexusEdge(x,edges=[[0,1],[1,2]]).select([0,2],[0,0]),1)

    def test_bad_edges(self):
        for edges in ([[0,0]],[[1,2]],[[0,1],[1,0]],[[0.0,1.0]]):
            with self.assertRaises(ValueError):NexusEdge([[0],[1]],edges=edges)

    def test_bad_grid(self):
        for x in ([[0],[0]],[[1],[np.inf]],[],[1,2]):
            with self.assertRaises(ValueError):NexusEdge(x)

    def test_invalid_input(self):
        e=NexusEdge([[0],[1],[2]])
        for s,y in [([],[]),([0,0],[2,2]),([0,1,2],[1,1,1]),([-1],[1]),([0],[np.nan]),([0],[1,2]),([3],[0])]:
            with self.assertRaises(ValueError):e.select(s,y)

    def test_shifted_threshold(self):
        x=[[0],[.25],[.5],[.75],[1]]
        self.assertEqual(NexusEdge(x).select([0,4],[-1,2]),
                         NexusEdge(x,threshold=12).select([0,4],[11,14]))

    def test_normalization(self):
        np.testing.assert_equal(_norm(np.array([0.,1e-12])),[0,0])
        np.testing.assert_equal(_norm(np.array([0.,1.,2.])),[0,.5,1])
