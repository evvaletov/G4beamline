// BLSectorSolids.hh, 28 December 2026
// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef BLSECTORSOLIDS_HH
#define BLSECTORSOLIDS_HH

#include <algorithm>
#include <cmath>
#include <vector>

#include "G4Tubs.hh"
#include "G4GeometryTolerance.hh"
#include "G4SubtractionSolid.hh"
#include "BLElement.hh"

/// The geometry command tests the placed solids, independently of the
/// extent of the magnetic field. The origin of the element is the centre
/// of its entrance face. The G4Tubs axis is parallel to local y.
class BLSectorSolids {
	const double centre;
	const G4Tubs *aperture, *iron;
	const G4VSolid *shell;
	const bool open;

public:
	// Use a complete annulus for the cut. It has no pole faces that can
	// coincide with the iron, even for a weak bend of very large radius.
	// Allow for rounding of equivalent radii and half-heights. Overcut
	// only the tool, never the aperture placed next to other elements.
	static G4VSolid *makeShell(const G4String &name, G4Tubs *body, const G4Tubs *bore) {
		const auto *tol = G4GeometryTolerance::GetInstance();
		const double dr = tol->GetRadialTolerance();
		const double dy = tol->GetSurfaceTolerance();
		double inner = bore->GetInnerRadius(), outer = bore->GetOuterRadius();
		if(outer <= body->GetInnerRadius()+dr || inner >= body->GetOuterRadius()-dr)
			return body;
		const double pad = 0.1*mm;
		if(inner <= body->GetInnerRadius()+dr)
			inner = std::max(0.0,body->GetInnerRadius()-pad);
		if(outer >= body->GetOuterRadius()-dr) outer = body->GetOuterRadius()+pad;
		double height = bore->GetZHalfLength();
		if(height >= body->GetZHalfLength()-dy) height = body->GetZHalfLength()+pad;
		auto *tool = new G4Tubs(name+"Cut",inner,outer,height,0,twopi);
		return new G4SubtractionSolid(name,body,tool);
	}

	// In either bend sense x lies between R-b and R-a*cos(angle),
	// up to the sign of the rotation. The origin is on the entrance.
	static double width(double angle, double radius, double inner, double outer) {
		return 2*std::max(std::abs(radius-outer),std::abs(radius-inner*std::cos(angle)));
	}

	BLSectorSolids(double theta, double radius, const G4Tubs *fieldTubs,
	               const G4Tubs *ironTubs, const G4VSolid *ironSolid,
	               bool openAperture = false)
		: centre(std::copysign(radius,theta)), aperture(fieldTubs),
		  iron(ironTubs), shell(ironSolid), open(openAperture) { }

	bool outside(const G4ThreeVector &local, double tolerance) const {
		const G4ThreeVector p(local.x()-centre,-local.z(),local.y());
		auto inside = [&](const G4VSolid *solid) {
			return solid && solid->Inside(p) == kInside &&
			       solid->DistanceToOut(p) > tolerance;
		};
		// For a filled bore, aperture union (iron minus aperture)
		// equals aperture union iron, including their common surface.
		return open ? !inside(shell) : !inside(aperture) && !inside(iron);
	}

	void sample(BLElement &element, int n, std::vector<G4ThreeVector> &points) const {
		points.clear();
		if(open && !shell) return;
		// The surface of the subtraction solid can include parts of
		// either tube. Keep the parts of the cut surface bounding iron.
		std::vector<G4ThreeVector> candidates;
		for(const G4Tubs *tube : {aperture,iron}) {
			if(!tube) continue;
			const double phi = tube->GetStartPhiAngle();
			element.generateTubs(iron ? n/2 : n, tube->GetInnerRadius(),
				tube->GetOuterRadius(), phi, phi+tube->GetDeltaPhiAngle(),
				2*tube->GetZHalfLength(), candidates);
			for(const auto &p : candidates) {
				if((open || tube==iron) && (!shell || shell->Inside(p)!=kSurface))
					continue;
				points.emplace_back(centre+p.x(),p.z(),-p.y());
			}
		}
	}
};
#endif
