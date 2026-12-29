// BLSectorGeometry.hh, 28 December 2026
// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef BLSECTORGEOMETRY_HH
#define BLSECTORGEOMETRY_HH

#include <algorithm>
#include <cmath>
#include <limits>

#include "BLCoordinateTransform.hh"
#include "BLElementField.hh"

/// Coordinates relative to the centre of curvature. The input angle is
/// signed, in radians, and its magnitude must be in (0, pi/2].
class BLSectorGeometry {
	const double inner, outer, halfHeight;
	const double sine, cosine, margin;
public:
	const double sign, angle;

	BLSectorGeometry(const G4ThreeVector &centre, double theta, double r1,
	                 double r2, double height) :
		inner(r1), outer(r2), halfHeight(height/2),
		sine(std::sin(std::abs(theta))), cosine(std::cos(theta)),
		// Subtracting the global centre costs precision even for a
		// one-metre element a kilometre from the origin.
		margin(32*std::numeric_limits<double>::epsilon()*
		       std::max({r2,height,std::abs(centre.x()),std::abs(centre.y()),std::abs(centre.z())})),
		sign(theta>0 ? 1.0 : -1.0), angle(std::abs(theta)) { }

	/// Enclose the arc and both straight fringe regions. Transform all
	/// eight corners, including when the parent volume is rotated.
	void setBounds(BLElementField &field, const BLCoordinateTransform &frame,
	               double fringe=0.0) const {
		const double uMin = inner*cosine-fringe*sine;
		const double zMax = outer*sine+fringe*cosine;
		for(int i=0; i<8; ++i) {
			double local[4] = {
				-sign*((i&1) ? outer+margin : uMin-margin),
				((i&2) ? 1.0 : -1.0)*(halfHeight+margin),
				(i&4) ? zMax+margin : -fringe-margin, 0.0
			};
			double global[4];
			frame.getGlobal(local,global);
			field.setGlobalPoint(global);
		}
	}

	/// Return the radius, bend angle and signed distance beyond the
	/// nearest end face. In the body the last quantity is zero.
	bool locate(const G4ThreeVector &point, double fringe, double &radius,
	            double &alpha, double &offset) const {
		if(std::abs(point[1]) > halfHeight+margin) return false;
		// The entrance radius u is positive for either sense of bending.
		const double u = -sign*point[0], z = point[2];
		const double beyond = z*cosine-u*sine;
		if(z < -fringe-margin || beyond > fringe+margin) return false;
		// A hard-edge exit belongs to the following element. Using two
		// closed sectors would count the field twice at a common face.
		if(fringe == 0 && beyond >= -margin) return false;

		if(z < -margin) {
			radius = u;
			alpha = 0.0;
			offset = z;
		} else if(beyond > margin) {
			radius = u*cosine+z*sine;
			alpha = angle;
			offset = beyond;
		} else {
			radius = std::hypot(u,z);
			alpha = beyond >= -margin ? angle : std::clamp(std::atan2(z,u),0.0,angle);
			offset = 0.0;
		}
		return radius >= inner-margin && radius <= outer+margin;
	}
};
#endif
