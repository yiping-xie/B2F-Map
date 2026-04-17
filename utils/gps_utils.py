'''
MIT License
Copyright (c) 2019 Michail Kalaitzakis

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
'''

import numpy as np
import math

class GPS_utils:
	'''
		Contains the algorithms to convert a gps signal (longitude, latitude, height)
		to a local cartesian ENU system and vice versa
		
		Use setENUorigin(lat, lon, height) to set the local ENU coordinate system origin
		Use geo2enu(lat, lon, height) to get the position in the local ENU system
		Use enu2geo(x_enu, y_enu, z_enu) to get the latitude, longitude and height
	'''
	
	def __init__(self):
		# Geodetic System WGS 84 axes
		self.a  = 6378137.0
		self.b  = 6356752.314245
		self.a2 = self.a * self.a
		self.b2 = self.b * self.b
		self.e2 = 1.0 - (self.b2 / self.a2)
		self.e  = self.e2 / (1.0 - self.e2)
		
		# Local ENU Origin
		self.latZero = None
		self.lonZero = None
		self.hgtZero = None
		self.xZero = None
		self.yZero = None
		self.zZero = None
		self.R = np.asmatrix(np.eye(3))

	def setENUorigin(self, lat, lon, height):
		# Save origin lat, lon, height
		self.latZero = lat
		self.lonZero = lon
		self.hgtZero = height
		
		# Get origin ECEF X,Y,Z
		origin = self.geo2ecef(self.latZero, self.lonZero, self.hgtZero)		
		self.xZero = origin.item(0)
		self.yZero = origin.item(1)
		self.zZero = origin.item(2)
		self.oZero = np.array([[self.xZero], [self.yZero], [self.zZero]])
		
		# Build rotation matrix
		phi = np.deg2rad(self.latZero)
		lmd = np.deg2rad(self.lonZero)
		
		cPhi = np.cos(phi)
		cLmd = np.cos(lmd)
		sPhi = np.sin(phi)
		sLmd = np.sin(lmd)
		
		self.R[0, 0] = -sLmd
		self.R[0, 1] =  cLmd
		self.R[0, 2] =  0.0
		self.R[1, 0] = -sPhi * cLmd
		self.R[1, 1] = -sPhi * sLmd
		self.R[1, 2] =  cPhi
		self.R[2, 0] =  cPhi * cLmd
		self.R[2, 1] =  cPhi * sLmd
		self.R[2, 2] =  sPhi
	
	def geo2ecef(self, lat, lon, height):
		phi = np.deg2rad(lat)
		lmd = np.deg2rad(lon)
		
		cPhi = np.cos(phi)
		cLmd = np.cos(lmd)
		sPhi = np.sin(phi)
		sLmd = np.sin(lmd)
		
		N = self.a / np.sqrt(1.0 - self.e2 * sPhi * sPhi)
		
		x = (N + height) * cPhi * cLmd
		y = (N + height) * cPhi * sLmd
		z = ((self.b2 / self.a2) * N + height) * sPhi
		
		return np.array([[x], [y], [z]])
	
	def ecef2enu(self, x, y, z):
		ecef = np.array([[x], [y], [z]])
		
		return self.R * (ecef - self.oZero)
	
	def geo2enu(self, lat, lon, height):
		ecef = self.geo2ecef(lat, lon, height)
		
		return self.ecef2enu(ecef.item(0), ecef.item(1), ecef.item(2))
	
	def ecef2geo(self, x, y, z):
		p = np.sqrt(x*x + y*y)
		q = np.arctan2(self.a * z, self.b * p)
		
		sq = np.sin(q)
		cq = np.cos(q)
		
		sq3 = sq * sq * sq
		cq3 = cq * cq * cq
		
		phi = np.arctan2(z + self.e * self.b * sq3, p - self.e2 * self.a * cq3)
		lmd = np.arctan2(y, x)
		v = self.a / np.sqrt(1.0 - self.e2 * np.sin(phi) * np.sin(phi))

		lat = np.rad2deg(phi)
		lon = np.rad2deg(lmd)		
		h = (p / np.cos(phi)) - v
		
		return np.array([[lat], [lon], [h]])
		
	def enu2ecef(self, x, y, z):
		lmd = np.deg2rad(self.latZero)
		phi = np.deg2rad(self.lonZero)
		
		cPhi = np.cos(phi)
		cLmd = np.cos(lmd)
		sPhi = np.sin(phi)
		sLmd = np.sin(lmd)
		
		N = self.a / np.sqrt(1.0 - self.e2 * sLmd * sLmd)
		
		x0 = (self.hgtZero + N) * cLmd * cPhi
		y0 = (self.hgtZero + N) * cLmd * sPhi
		z0 = (self.hgtZero + (1.0 - self.e2) * N) * sLmd
		
		xd = -sPhi * x - cPhi * sLmd * y + cLmd * cPhi * z
		yd =  cPhi * x - sPhi * sLmd * y + cLmd * sPhi * z
		zd =  cLmd * y + sLmd * z
		
		return np.array([[x0+xd], [y0+yd], [z0+zd]])
	
	def enu2geo(self, x, y, z):
		ecef = self.enu2ecef(x, y, z)
		
		return self.ecef2geo(ecef.item(0), ecef.item(1), ecef.item(2))
	


def LatLonToLocalCart(lat,lon, referenceMeridian):
    """
    referenceMeridian is in deg
    meridianConvergence is in radians
    """
    falseEasting = 500000;
    if np.any(lat<0):
        falseNorthing = 10000000;
    else:
        falseNorthing = 0;
    


    #Define indata
    a = 6378137;
    f = 1/ 298.257223563;
    lambda0 = referenceMeridian*np.pi/180;
    k0 = 0.99996;

    phi = lat*np.pi/180;
    lambda_ = lon*np.pi/180;

    #Calculations

    # Constants
    n  = f/(2 - f);
    A = (a / (1 + n))* (1 + (0.25 * n**2) + ((1.0 / 64.0) * n**4 ));

    alfa1 = 1/2*n - 2/3*n**2 + 5/16*n**3;
    alfa2 = 13/48*n**2 - 3/5*n**3;
    alfa3 = 61/240*n**3;

    # intermediate values

    t = np.sinh(math.atanh(np.sin(phi)) - 2*np.sqrt(n)/(1+n)*math.atanh(2*np.sqrt(n)/(1+n)*np.sin(phi)));
    xiPrim = np.arctan(t/np.cos(lambda_ - lambda0));
    etaPrim = math.atanh(np.sin(lambda_ - lambda0)/np.sqrt(1+t**2));
    sigma = 1 + 2*alfa1*np.cos(2*xiPrim)*np.cosh(2*etaPrim) + 4*alfa2*np.cos(4*xiPrim)*np.cosh(4*etaPrim) + 6*alfa3*np.cos(6*xiPrim)*np.cosh(6*etaPrim);

    tau = 2*alfa1*np.sin(2*xiPrim)*np.sinh(2*etaPrim) + 4*alfa2*np.sin(4*xiPrim)*np.sinh(4*etaPrim) + 6*alfa3*np.sin(6*xiPrim)*np.sinh(6*etaPrim);

    # Final formula

    easting = falseEasting + k0*A*(etaPrim + alfa1*np.cos(2*xiPrim)*np.sinh(2*etaPrim) + alfa2*np.cos(4*xiPrim)*np.sinh(4*etaPrim) + alfa3*np.cos(6*xiPrim)*np.sinh(6*etaPrim));

    northing = falseNorthing + k0*A*(xiPrim + alfa1*np.sin(2*xiPrim)*np.cosh(2*etaPrim) + alfa2*np.sin(4*xiPrim)*np.cosh(4*etaPrim) + alfa3*np.sin(6*xiPrim)*np.cosh(6*etaPrim));

    k = k0*A/a*np.sqrt((1 + ((1 - n)/(1 + n)*np.tan(phi))**2)*(sigma**2 + tau**2)/(t**2 + np.cos(lambda_ - lambda0)**2));

    gamma = np.arctan((tau*np.sqrt(1+t**2) + sigma*t*np.tan(lambda_-lambda0))/(sigma*np.sqrt(1+t**2) - tau*t*np.tan(lambda_-lambda0)));

    meridianConvergence = gamma;
    return northing, easting, referenceMeridian, meridianConvergence


def traj_align(gndtruth, traj_est):
	#UNTITLED Summary of this function goes here
	#   Detailed explanation goes here
	# gndtruth Nx3
	# traj_est Nx3

	# Rename the variables for better readability
	P  = gndtruth.T;
	Ph = traj_est.T;

	# Dimension
	N = P.shape[1];

	# mean
	muP  = np.mean(P,  1);
	muPh = np.mean(Ph, 1);

	P_bar  = P  - muP.reshape(-1,1);
	Ph_bar = Ph - muPh.reshape(-1,1);

	SIGMA = P_bar@Ph_bar.T/N;

	[U, D, V] = np.linalg.svd(SIGMA);
	
	# I think somehow we need to to this for np.linalg.svd to match matlab svd
	V = V.T;

	W = np.zeros((3, 3));
	if np.linalg.det(U)*np.linalg.det(V) < 0:
		W = np.diag([1, 1, -1]);
	else:
		W = np.eye(3);
	

	rotation    = U@W@V.T;
	translation = muP - rotation@muPh;

	return rotation, translation