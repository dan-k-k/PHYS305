# LHC.py
import numpy as np

class LHC:
    def __init__(self, magnetic_field_strength):
        self.magnetic_field_strength = magnetic_field_strength
    
    def magnetic_field_effect(self, particle):
        # Apply the effect of the magnetic field on the particle (e.g., deflection)
        # This is a simplified example and would need actual physics calculations
        particle.px -= self.magnetic_field_strength
        particle.py += self.magnetic_field_strength
        return particle

class Particle:
    def __init__(self, px, py, pz, Q, m):
        self.px = px
        self.py = py
        self.pz = pz
        self.Q = Q
        self.m = m
    
    def reduce_energy(self, energy_loss):
        # Simulate energy loss of the particle
        # This is a simplified example and would need actual physics calculations
        self.pz -= energy_loss
        return self
    
    def __str__(self):
        return f"Particle with mass {self.m} MeV, charge {self.Q}e\n(px, py, pz) = ({self.px}, {self.py}, {self.pz}) MeV"
