// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	BLCMDidealsectorbend.cc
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
*/

#include "BLSectorBend.hh"
#include "BLTune.hh"

/// Uniform vertical field, also available without a physical aperture volume.
class BLCMDidealsectorbend : public BLSectorBend {
	G4double By = 0;
	class Field;
	const char *fieldError() const override {
		return std::isfinite(By) ? nullptr : "invalid By.";
	}
	BLElementField *makeField(const BLCoordinateTransform &frame) const override;
public:
	BLCMDidealsectorbend() {
		registerCommand(BLCMDTYPE_ELEMENT);
		setSynopsis("construct an ideal sector bending magnet.");
		setDescription("The position is the centre of the entrance face. The field is "
			"uniform along local Y, including the entrance and excluding the exit face. Use 0 < |angle| <= 90 degrees. "
			"Positive angles bend towards +X. For centreline coordinates, follow "
			"the magnet with cornerarc. With openAperture=1 only the iron is placed. "
			"The field still fills the aperture. There is no field in the iron. "
			"Use kill=1 to stop particles that enter it.");
	}
	BLCMDidealsectorbend(const BLCMDidealsectorbend &r) : BLSectorBend(r) {
		BLTune::copyTunableArg(&By,&r.By);
	}
	BLCMDidealsectorbend *clone() override { return new BLCMDidealsectorbend(*this); }
	G4String commandName() override { return "idealsectorbend"; }
	void defineNamedArgs() override {
		BLSectorBend::defineNamedArgs();
		argTunable(By,"By","Magnetic field (Tesla).",tesla);
		argInt(openAperture,"openAperture","Set nonzero to omit the physical aperture volume.");
	}
};

BLCMDidealsectorbend defaultIdealSectorBend;

class BLCMDidealsectorbend::Field : public BLElementField {
	BLCoordinateTransform frame;
	BLSectorGeometry sector;
	G4ThreeVector vertical;
	const G4double &By;  // keep the live value for tune
public:
	Field(const BLCoordinateTransform &f, const BLCMDidealsectorbend &bend)
		: frame(f), sector(frame.getPosition(),bend.angle,bend.fieldInnerRadius,
		                   bend.fieldOuterRadius,bend.fieldHeight),
		  vertical(frame.getRotationInverse()*G4ThreeVector(0,1,0)), By(bend.By) {
		sector.setBounds(*this,frame);
	}

	void addFieldValue(const G4double point[4], G4double field[6]) const override {
		G4ThreeVector local;
		frame.getLocal(local,G4ThreeVector(point[0],point[1],point[2]));
		double radius, alpha, offset;
		if(!sector.locate(local,0,radius,alpha,offset)) return;
		for(int i=0; i<3; ++i) field[i] += By*vertical[i];
	}
};

BLElementField *BLCMDidealsectorbend::makeField(const BLCoordinateTransform &frame) const
{
	return new Field(frame,*this);
}
