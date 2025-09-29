# ParticleTracker.py
import numpy as np
import matplotlib.pyplot as plt
import copy
import Particle as p

class ParticleTracker:
    '''
    Particle Tracker class
    '''

    def __init__(self, particle, tfinal, dt):
        # deepcopy ensures to really create a new object with the same content
        # a simple "=" opertion would just create a reference to the same object
        self.particle_in = copy.deepcopy(particle)
        self.particle_out = copy.deepcopy(particle)

        # the step size and the target time
        self._dt    = dt
        self._tfinal = tfinal

        # step counter
        self._nsteps = 0

        # prepare storage for the E-momentum-time-pos (8 components) as the particle moves along
        # calculate the expected number of steps and generously double and add 100
        maxsteps = self._tfinal/self._dt
        self.track = np.zeros( (int(maxsteps*2)+100,9) )
        
        # save the first point
        kinetic_energy = self.particle_in.E - self.particle_in.m
        #print("this is a test ",self.particle_in.state[:], [kinetic_energy])
        self.track[0] = np.append(self.particle_in.state, kinetic_energy)
        #print("kinetic energy: ", kinetic_energy)
        #print("track: ", self.track[0])

    def propagate(self, experiment):

        t = self.particle_in.t
        while t < self._tfinal:

            # take a step by dt, make sure the last step reaches the target exactly
            dt = self._dt
            if t+1.05*dt > self._tfinal:
                dt = self._tfinal - t

            step = self.dostep(dt)

            # update time and number of steps taken
            t = self.particle_out.t
            self._nsteps += 1

            # store the current E-momentum-time-pos
            kinetic_energy = self.particle_out.E - self.particle_out.m
            self.track[self._nsteps] = np.concatenate((self.particle_out.state[:], [kinetic_energy]))


        # we've reached the target time
        # cut the track data and return the number of taken steps
        self.track = self.track[:self._nsteps+1]
        return self._nsteps


    def dostep(self, dt):
        '''
        Make one Step of dt - RK2 method
        '''

    # get the current state of particle as array of 8 elements: y=(E,px,py,pz,t,x,y,z)
        y = self.particle_out.state

        # Runge-Kutta 4th order steps
        k1 = self.get_differential(y)
        k2 = self.get_differential(y + 0.5 * dt * k1)
        k3 = self.get_differential(y + 0.5 * dt * k2)
        k4 = self.get_differential(y + dt * k3)

        step = (1/6) * (k1 + 2*k2 + 2*k3 + k4) * dt

        y += step
        return step

    def get_differential(self, y):
        '''
        calculate the differential f(t, y(t))
        input is current state y = (E, px, py, pz, t, x, y, z)
        output is the time differential if this vector dy/dt = d/dt (E, px, py, pz, t, x, y, z)
        that is equal to (dE/dt, dpx/dt, dpy/dt, dpz/dt, 1, vx, vy, vz, )
        component 0 is the change in Energy q*(v . E)
        components 1-3 are the vectorial Lorentz force q*c(E + (v x B))
        component 4 is trivially dt/dt=1
        components 5-8 are the relativistic speed given by v=c*p/E
        unfortuantely some numpy vector operations are very slow, so cannot use np.cross(v,B)
        '''

        c = p.Particle.c
        Q = self.particle_out.Q*1E-6 # conversion of units requires 1E-6 factor
        v = (c/y[0])*y[1:4] # relativistic speed c/E*p

        '''
        define an external vectorial E (V/m) and B (Tesla) fields at current position 
        given by pos (that has time=y[4], xcoord=y[5], ycoord=y[6], zcoord=y[7]).
        '''
        E = np.zeros(3)
        #if abs(y[5]) < 0.005 and abs(y[6]) < 0.001:
         #   E[0] = 1e6
        
        B = np.zeros(3)
        if y[5]**2 + y[6]**2 < 1.44:
            #B[2] = 400. # 4
            B[2] = 4. # 4

        time = y[4]
        xcoord = y[5]
        ycoord = y[6]
        zcoord = y[7]
        # z-component of B-field (B[2]) is 3 Tesla everywhere, i.e. no dependence on time, xcoord etc.
        # B[2] = 3.

        f = np.array([Q*(np.dot(E,v)),
                      Q*c*(E[0] + v[1]*B[2]-v[2]*B[1]),
                      Q*c*(E[1] + v[2]*B[0]-v[0]*B[2]),
                      Q*c*(E[2] + v[0]*B[1]-v[1]*B[0]),
                      1.,
                      v[0],
                      v[1],
                      v[2]])

        return f
