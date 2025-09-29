# Cylinder.py
import numpy as np

class Cylinder:

    def __init__(self, centre, inner, outer, height, material=None):
        assert outer >= inner
        self.centre = np.array(centre)
        self.inner = inner
        self.outer = outer
        self.height = height
        self.material = material

    def is_inside(self, xyz):
        '''
        Test if point xyz=(x, y, z) is inside the cylinder
        '''

        radius = np.linalg.norm(np.array(xyz)[:2] - self.centre[:2])
        if self.inner <= radius <= self.outer and \
                self.centre[2] - 0.5 * self.height <= xyz[2] <= self.centre[2] + 0.5 * self.height:
            return True
        else:
            return False

    def volume(self):
        V = np.pi * (self.outer**2 - self.inner**2) * self.height
        return V

    def __str__(self):
        output = f"Cylinder with inner radius {self.inner}, outer radius {self.outer}, "
        output += f"height {self.height} at centre {self.centre}\n"
        output += f"{self.material.__str__()}\n"
        output += f"Volume = {self.volume():.4f} m^3"
        return output
