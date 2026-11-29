import unittest
import pandas as pd
from graph import features, rewire, signature


class GraphTests(unittest.TestCase):
    def test_rewire_preserves_directed_and_unique_degrees(self):
        edges = {(f"L{i}", f"R{i}") for i in range(16)} | {("X", "Y"), ("Y", "X"), ("Z", "off")}
        atlas = {v for pair in edges for v in pair} - {"off"}
        new, audit = rewire(edges, atlas, 1)
        self.assertEqual(signature(edges, atlas), signature(new, atlas))
        self.assertTrue({("X", "Y"), ("Y", "X"), ("Z", "off")} <= new)
        self.assertLess(audit["undirected_edge_retention"], .5)
        self.assertEqual(new, rewire(edges, atlas, 1)[0])
        self.assertNotEqual(new, rewire(edges, atlas, 2)[0])
        self.assertFalse(any(a == b for a, b in new))

    def test_production_uses_both_orientations_and_zero_fills(self):
        v = pd.DataFrame({"x": [1.11111, 4.55555, -2.55555, 9]},
                         index=pd.Index(list("abcd"), name="ensembl_id"))
        f = features({("a", "b"), ("c", "a"), ("c", "off")}, v)
        self.assertEqual(f.x.tolist(), [4.556, 1.111, 1.111, 0])


if __name__ == "__main__":
    unittest.main()
