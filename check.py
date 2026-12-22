"""Cross-check every tile count against exported centroid coordinates."""
import json
from analysis import np, OUT, TILE

s = json.loads((OUT/'summary.json').read_text())
rows = np.genfromtxt(OUT/'tiles.csv', delimiter=',', names=True)
points = np.loadtxt(OUT/'centroids.csv',delimiter=',',skiprows=1)
assert len(rows) == s['tiles']
assert rows['pixels'].sum() == s['width']*s['height']
assert np.all(rows['tissue_px'] <= rows['pixels'])
assert np.isclose(rows['mm2'].sum(),s['tissue_mm2'])
assert len(points) == s['candidates'] == rows['count'].sum()
assert (points >= 0).all() and (points < [s['width'],s['height']]).all()
x,y = (points//TILE).astype(int).T
actual = np.bincount(y*len(set(rows['x']))+x,minlength=len(rows))
np.testing.assert_array_equal(actual,rows['count'])
print('Slide coverage, area and centroid counts agree.')
