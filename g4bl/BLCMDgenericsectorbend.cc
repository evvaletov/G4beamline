// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	BLCMDgenericsectorbend.cc
/*
 This source file is part of G4beamline, http://g4beamline.muonsinc.com
 Copyright (C) 2002-2013 by Tom Roberts, all rights reserved.

 This program is free software; you can redistribute it and/or
 modify it under the terms of the GNU General Public License
 as published by the Free Software Foundation; either version 2
 of the License, or (at your option) any later version.

 This program is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 GNU General Public License for more details.

 http://www.gnu.org/copyleft/gpl.html


 This class is written by Yu Bao, 03/21/2016, baoyubaoyu@gmail.com

 */

#include "BLSectorBend.hh"
#include "BLEngeFunction.hh"

const G4double FRINGE_ACCURACY = 1.0e-4;

/// Sector with normal and skew components through octupole (Yu Bao, 2016).
class BLCMDgenericsectorbend : public BLSectorBend {
	G4double SolenoidalField = 0, DipoleField = 0;
	G4double QuadrupoleField = 0, SkewQuadrupoleField = 0;
	G4double SextupoleField = 0, SkewSextupoleField = 0;
	G4double OctupoleField = 0, SkewOctupoleField = 0;
	G4double fringe = 0, fringeFactor = 1;
	class Field;
	const char *fieldError() const override;
	BLElementField *makeField(const BLCoordinateTransform &frame) const override;
public:
	BLCMDgenericsectorbend() {
		registerCommand(BLCMDTYPE_ELEMENT);
		setSynopsis("construct a generic sector bending magnet.");
		setDescription("The position is the centre of the entrance face. "
			"Use 0 < |angle| <= 90 degrees. Positive angles bend towards +X. Hard edges include only the entrance face. "
			"For centreline coordinates, follow the magnet with cornerarc. "
			"The transverse expansion uses inward x and vertical y. "
			"The end fields use the nearer pole face. The reference path is circular "
			"inside the magnet with straight tangents outside. Off the median plane "
			"the change of curvature can give a field jump at the faces, even in quadratic terms. "
			"Use a field map for overlapping ends or a continuous three-dimensional fringe. "
			"There is no field in the iron. Use kill=1 to stop particles that enter it.");
	}
	BLCMDgenericsectorbend *clone() override { return new BLCMDgenericsectorbend(*this); }
	G4String commandName() override { return "genericsectorbend"; }
	void defineNamedArgs() override;
};

BLCMDgenericsectorbend defaultGenericSectorBend;

void BLCMDgenericsectorbend::defineNamedArgs()
{
	BLSectorBend::defineNamedArgs();
	argDouble(SolenoidalField,"SolenoidalField","Longitudinal field inside the arc (Tesla), hard edges only.",tesla);
	argDouble(DipoleField,"DipoleField","Dipole field (Tesla).",tesla);
	argDouble(QuadrupoleField,"QuadrupoleField","Quadrupole field (Tesla/meter).",tesla/meter);
	argDouble(SkewQuadrupoleField,"SkewQuadrupoleField","Skew Quadrupole field (Tesla/meter).",tesla/meter);
	argDouble(SextupoleField,"SextupoleField","Sextupole Field (T/m^2).",tesla/meter/meter);
	argDouble(SkewSextupoleField,"SkewSextupoleField","Skew Sextupole Field (T/m^2).",tesla/meter/meter);
	argDouble(OctupoleField,"OctupoleField","Octupole Field (T/m^3).",tesla/meter/meter/meter);
	argDouble(SkewOctupoleField,"SkewOctupoleField","Skew Octupole field (T/m^3).",tesla/meter/meter/meter);

	argDouble(fringe,"fringe","Set non-zero for dipole and higher multipole fringes.");
	argDouble(fringeFactor,"fringeFactor","Fringe depth factor (1.0).");

}

const char *BLCMDgenericsectorbend::fieldError() const
{
	for(double value : {SolenoidalField,DipoleField,QuadrupoleField,SkewQuadrupoleField,
	                    SextupoleField,SkewSextupoleField,OctupoleField,SkewOctupoleField})
		if(!std::isfinite(value)) return "non-finite field coefficient.";
	const double depth = fringeFactor*fieldHeight;
	if(!std::isfinite(fringe) || (fringe != 0 &&
	   (!(depth>0) || !std::isfinite(4*depth) || !std::isfinite(1/(depth*depth*depth)))))
		return "fringe depth must be positive and finite.";
	return nullptr;
}

class BLCMDgenericsectorbend::Field : public BLElementField {
	BLCoordinateTransform global2local;
	const G4RotationMatrix rotation;
	const BLCMDgenericsectorbend &bend;
	const BLSectorGeometry sector;
	const G4double fieldRadius, fringeDepth;
	G4double fringeMaxZ = 0;
	const BLEngeFunction enge_Dipole{ENGE_BEND};
	const BLEngeFunction enge_Quad{ENGE_QUAD}; // also used for higher orders in 3.08
public:
	Field(const BLCoordinateTransform &frame, const BLCMDgenericsectorbend &element);
	void addFieldValue(const G4double point[4], G4double field[6]) const override;
};

BLElementField *BLCMDgenericsectorbend::makeField(const BLCoordinateTransform &frame) const
{
	return new Field(frame,*this);
}

BLCMDgenericsectorbend::Field::Field(const BLCoordinateTransform &frame,
                                     const BLCMDgenericsectorbend &element)
	: global2local(frame), rotation(global2local.getRotationInverse()), bend(element),
	  sector(global2local.getPosition(),bend.angle,bend.fieldInnerRadius,bend.fieldOuterRadius,bend.fieldHeight),
	  fieldRadius(bend.fieldCenterRadius), fringeDepth(bend.fringeFactor*bend.fieldHeight)
{
	if(bend.fringe != 0) {
		// With the nearest-end approximation a nonzero derivative at
		// the centre reverses sign there. A new profile needs magnet data.
		const double mid = -0.5*sector.angle*fieldRadius/fringeDepth;
		if(1-enge_Dipole(mid) > FRINGE_ACCURACY || 1-enge_Quad(mid) > FRINGE_ACCURACY)
			G4Exception("genericsectorbend","Overlapping end fields",JustWarning,
				"The nearest-end approximation can give a discontinuous longitudinal field "
				"at mid-bend. Use a field map for a short magnet.");
		if(bend.SolenoidalField != 0.0)
			G4Exception("genericsectorbend","Solenoidal hard edges",JustWarning,
				"No end profile for SolenoidalField. Its contribution ends at the pole faces.");
		// Both Enge polynomials are cut off outside |u| <= 4.
		// Measure in fringe depths, including for a large fringeFactor.
		for(int i=1; i<=41; ++i) {
			const double u = i/10.0;
			fringeMaxZ = u*fringeDepth;
			if(std::max(enge_Dipole(u),enge_Quad(u)) < FRINGE_ACCURACY)
				break;
		}
	}
	sector.setBounds(*this,global2local,fringeMaxZ);
}

void BLCMDgenericsectorbend::Field::addFieldValue(const G4double point[4], G4double field[6]) const
{
	G4ThreeVector global(point[0],point[1],point[2]);
	G4ThreeVector local;
	global2local.getLocal(local,global);
	double radius, alpha, offset;
	if(!sector.locate(local,fringeMaxZ,radius,alpha,offset)) return;
	// x points towards the centre. In the arc the longitudinal metric
	// factor is 1 + K*x = radius/fieldRadius. The end tangents are straight.
	const double K = offset == 0.0 ? -1.0/fieldRadius : 0.0;
	const double x = fieldRadius-radius, y = local[1];

	const double bs = offset == 0.0 && alpha < sector.angle ? bend.SolenoidalField : 0.0;
	G4double b0=bend.DipoleField;	//Dipole
	G4double b1=bend.QuadrupoleField;	//Quadrupole
	G4double a1=bend.SkewQuadrupoleField;	//Skew Quadrupole
	G4double b2=bend.SextupoleField;	//Sextupole
	G4double a2=bend.SkewSextupoleField;	//Sextupole rotated
	G4double b3=bend.OctupoleField;	//Octupole
	G4double a3=bend.SkewOctupoleField;	//Octupole rotated

	double b0_prime=0, b0_second=0, b0_third=0;
	double a1_prime=0, a1_second=0, b1_prime=0, b1_second=0;
	double a2_prime=0, b2_prime=0;

	if(fringeMaxZ > 0.0) {
		const bool exit = alpha > sector.angle/2;
		const double ds = exit ? 1.0/fringeDepth : -1.0/fringeDepth;
		const double distance = (exit ? alpha-sector.angle : alpha)*fieldRadius+offset;
		const double u = distance*ds;
		// Differentiate the envelope once, with the sign of du/ds.
		// The strengths below are the unattenuated coefficients.
		b0_prime = b0*enge_Dipole.prime(u)*ds;
		b0_second = b0*enge_Dipole.second(u)*ds*ds;
		b0_third = b0*enge_Dipole.third(u)*ds*ds*ds;
		const double quad1 = enge_Quad.prime(u)*ds;
		const double quad2 = enge_Quad.second(u)*ds*ds;
		a1_prime = a1*quad1;
		b1_prime = b1*quad1;
		a1_second = a1*quad2;
		b1_second = b1*quad2;
		a2_prime = a2*quad1;
		b2_prime = b2*quad1;
		b0 *= enge_Dipole(u);
		const double quad = enge_Quad(u);
		a1 *= quad;
		b1 *= quad;
		a2 *= quad;
		b2 *= quad;
		a3 *= quad;
		b3 *= quad;
	}
	// Up to third order in (x,y), with a constant solenoidal strength.
	// A, C and D occur in both transverse derivatives of the potential.
	const double A = 2*a2 + K*a1;
	const double C = 6*a3 + a1_second + 2*K*a2 - 2*K*K*a1;
	const double D = 6*b3 + b1_second + 2*K*(b2-b0_second) - K*K*b1;
	const double Bx = a1*x + b1*y + a2*x*x + 2*b2*x*y - A*y*y/2
			+ a3*x*x*x + 3*b3*x*x*y - C*x*y*y/2 - D*y*y*y/6;
	const double By = b0 + b1*x - a1*y + b2*x*x - A*x*y
			- (2*b2+b0_second+K*b1)*y*y/2 + b3*x*x*x
			- C*x*x*y/2 - D*x*y*y/2
			+ (6*a3+2*a1_second+4*K*a2-K*K*a1)*y*y*y/6;
	const double Bs = bs*(1-K*x*(1-K*x*(1-K*x))) + b0_prime*y
			+ a1_prime*(x*x-y*y)/2 + (b1_prime-K*b0_prime)*x*y
			+ (2*a2_prime-3*K*a1_prime)*x*x*x/6
			+ (b2_prime-K*b1_prime+K*K*b0_prime)*x*x*y
			- a2_prime*x*y*y - (2*b2_prime+b0_third+K*b1_prime)*y*y*y/6;
	const double c = cos(alpha), s = sin(alpha);
	G4ThreeVector B(sector.sign*(Bs*s+Bx*c), By, Bs*c-Bx*s);
	if(global2local.isRotated())
		B = rotation * B;
	field[0] += B[0];
	field[1] += B[1];
	field[2] += B[2];
}
