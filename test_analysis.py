import unittest
from skimage.draw import disk
from analysis import np, segment, field, TILE
from PIL import Image


class Tests(unittest.TestCase):
    def test_glass(self):
        mask, points = segment(np.full((128,128,3),255,np.uint8))
        self.assertFalse(mask.any())
        self.assertEqual(len(points),0)

    def test_boundary(self):
        rgb = np.full((160,TILE+100,3), [245,175,205],np.uint8)
        for x in [80,TILE,TILE+60]:
            rgb[disk((80,x),7)] = [60,30,100]

        class Slide:
            dimensions = (rgb.shape[1],rgb.shape[0])
            def read_region(self,xy,level,wh):
                return Image.fromarray(rgb).crop((*xy,xy[0]+wh[0],xy[1]+wh[1]))

        coords = []
        for x in (0,TILE):
            _,_,p = field(Slide(),x,0)
            coords.extend(p[:,1]+x)
        np.testing.assert_allclose(sorted(coords),[80,TILE,TILE+60],atol=1)


if __name__ == '__main__':
    unittest.main()
