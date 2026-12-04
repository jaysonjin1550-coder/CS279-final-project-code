import gudhi
import numpy as np

points = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
tree = gudhi.AlphaComplex(points=points).create_simplex_tree()
tree.compute_persistence()
intervals = tree.persistence_intervals_in_dimension(2)

np.testing.assert_equal(intervals.shape, (1, 2))
np.testing.assert_allclose(intervals[0], [8 / 3, 3])
print("Tetrahedron passed: one H2 interval, squared radii 8/3 to 3.")
