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

#include <algorithm>

#include "G4VisAttributes.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4VPhysicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Color.hh"
#include "G4UserLimits.hh"
#include "G4Material.hh"

#include "BLElement.hh"
#include "BLElementField.hh"
#include "BLSectorGeometry.hh"
#include "BLSectorSolids.hh"
#include "BLGlobalField.hh"
#include "BLParam.hh"
#include "BLManager.hh"
#include "BLTune.hh"
#include "BLKillTrack.hh"
#include "BLEngeFunction.hh"

const G4double FRINGE_ACCURACY=1.0e-4;

/**	BLCMDgenericsectorbend implements a generic bending magnet with a sector
 *	field. The magnet can be defined by the user as a multi-function magnet, up to octupole.
 *
 *	The sector axis is along Y, offset by fieldCenterRadius in the +X
 *	direction from the centerline, for angle>0. angle>0 means a left bend,
 *	while angle<0 means a right bend (toward -X).
 *
 *	The field is confined to the annular sector and, optionally, two
 *	straight fringe regions tangent to the reference arc at its ends.
 *
 *	NOTE: the width of this object is not correct (too hard to compute).
 *	That's OK as long as some element is placed both before and after it.
 **/
class BLCMDgenericsectorbend : public BLElement {
	G4double angle;
	G4double fieldCenterRadius;
	G4double fieldInnerRadius;
	G4double fieldOuterRadius;
	G4double fieldHeight;
	G4double ironInnerRadius;
	G4double ironOuterRadius;
	G4double ironHeight;
	G4String fieldMaterial;
	G4String fieldColor;
	G4String ironMaterial;
	G4String ironColor;
	G4int kill;
	G4double maxStep;
	G4Tubs *fieldTubs;
	G4Tubs *ironTubs;
	G4VSolid *ironSolid;
	////// Add arg for solenoidal, dipole, quadrupole, sextupole...
	////// Bao 3/17/16
	G4double SolenoidalField;
	G4double DipoleField;
	G4double SkewQuadrupoleField;
	G4double QuadrupoleField;
	G4double SextupoleField;
	G4double SkewSextupoleField;
	G4double OctupoleField;
	G4double SkewOctupoleField;
	
	//////// Add fringe field. Bao 4/18/2016 /////////////////////
	G4double fringe;
	G4double fringeFactor;
	
	friend class GenericSectorBendField;
public:
	/// Default constructor. Defines the command, args, etc.
	BLCMDgenericsectorbend();
	
	/// Destructor.
	virtual ~BLCMDgenericsectorbend() { }
	
	/// Copy constructor.
	BLCMDgenericsectorbend(const BLCMDgenericsectorbend& r);
	
	/// clone()
	BLElement *clone() { return new BLCMDgenericsectorbend(*this); }
	
	/// commandName() returns "genericsectorbend".
	G4String commandName() { return "genericsectorbend"; }
	
	/// command() implements the genericsectorbend command.
	int command(BLArgumentVector& argv, BLArgumentMap& namedArgs);
	
	/// defineNamedArgs() defines the named arguments for the command.
	void defineNamedArgs();
	
	/// construct() - construct the generic sector bending magnet
	void construct(G4RotationMatrix *relativeRotation,
				   G4ThreeVector relativePosition,
				   G4LogicalVolume *parent,
				   G4String parentName,
				   G4RotationMatrix *parentRotation,
				   G4ThreeVector parentPosition);
	
	/// Conservative dimensions about the centre of the entrance face.
	G4double getLength() {
		const double outer = ironHeight > 0 ? std::max(fieldOuterRadius,ironOuterRadius)
		                                    : fieldOuterRadius;
		return 2*outer*sin(fabs(angle));
	}
	G4double getWidth() {
		const double field = BLSectorSolids::width(angle,fieldCenterRadius,
		                                          fieldInnerRadius,fieldOuterRadius);
		if(ironHeight <= 0) return field;
		return std::max(field,BLSectorSolids::width(angle,fieldCenterRadius,
		                                           ironInnerRadius,ironOuterRadius));
	}
	G4double getHeight() { return std::max(fieldHeight,ironHeight); }

	/// getSurveyPoint() returns points in LOCAL coordinates.
	G4ThreeVector getSurveyPoint(int index) {
		if(index == 0) return G4ThreeVector(0.0,0.0,0.0);
		if(index == 1) {
			double z = fieldCenterRadius * sin(fabs(angle));
			double x = copysign(fieldCenterRadius * (1.0 - cos(angle)),angle);
			return G4ThreeVector(x,0.0,z);
		}
		throw "UNIMPLEMENTED";
	}
	
	/// isOK() returns true.
	G4bool isOK() { return true; }
	
	BLSectorSolids solids() const {
		return BLSectorSolids(angle,fieldCenterRadius,fieldTubs,
		                     ironTubs,ironSolid);
	}

	bool isOutside(G4ThreeVector &local, G4double tolerance) override {
		return solids().outside(local,tolerance);
	}

	void generatePoints(int npoints, std::vector<G4ThreeVector> &v) override {
		solids().sample(*this,npoints,v);
	}
};

BLCMDgenericsectorbend defaultGenericSectorBend;	// default object

/**	GenericSectorBendField represents one placement of a generic sector
 *	bending magnet.
 *
 **/
class GenericSectorBendField : public BLElementField {
	BLCoordinateTransform global2local;
	G4RotationMatrix rotation;
	BLSectorGeometry sector;
	G4double *SolenoidalField;
	G4double *DipoleField;
	G4double *SkewQuadrupoleField;
	G4double *QuadrupoleField;
	G4double *SextupoleField;
	G4double *SkewSextupoleField;
	G4double *OctupoleField;
	G4double *SkewOctupoleField;
	G4double fieldRadius;
	
	G4double fringeMaxZ;
	G4double fringeDepth;
	
	BLEngeFunction enge_Dipole;//Dipole Fringe
	BLEngeFunction enge_Quad;//Quad/SkewQ Fringe
	BLEngeFunction enge_Sext;//Sextupole or higher field fringe
	
public:
	/// constructor.
	GenericSectorBendField(BLCoordinateTransform& _global2local,
						   BLCMDgenericsectorbend *bend);
	
	/// addFieldValue() adds the field for this sector into field[].
	/// point[] is in global coordinates.
	void addFieldValue(const G4double point[4], G4double field[6]) const;
};


// Default constructor - be sure to use the default constructor BLElement()
BLCMDgenericsectorbend::BLCMDgenericsectorbend() : BLElement()
{
	// register the commandName(), and its synopsis and description.
	registerCommand(BLCMDTYPE_ELEMENT);
	setSynopsis("construct a generic sector bending magnet.");
	setDescription("The field region is an annular sector with optional end fringes.\n"
				   "Unlike most Elements, the position of the genericsectorbend\n"
				   "is the center of the front face of its field (aperture).\n"
				   "angle>0 bends to the left around Y; angle<0 bends right.\n"
				   "The only useful rotations are around the centerline Z.\n"
				   "This element should normally be followed immediately by a "
				   "cornerarc. Use 0 < |angle| <= 90 degrees.\n\n"
				   "Note that there is no field inside the 'iron'; this can "
				   "result in gross tracking errors for particles in the iron, "
				   "and implies that kill=1 is desirable.\n\n"
				   );
	
	// provide initial values for fields
	angle = 0.0;
	fieldCenterRadius = 0.0;
	fieldInnerRadius = 0.0;
	fieldOuterRadius = 0.0;
	fieldHeight = 0.0;
	ironInnerRadius = 0.0;
	ironOuterRadius = 0.0;
	ironHeight = 0.0;
	fieldMaterial = "Vacuum";
	fieldColor = "";
	ironMaterial = "Fe";
	ironColor = "";
	kill = 0;
	maxStep = -1.0;
	fieldTubs = 0;
	ironTubs = 0;
	ironSolid = 0;
	
	//// Added /////////////////////////////
	SolenoidalField = 0;
	DipoleField = 0;
	SkewQuadrupoleField = 0;
	QuadrupoleField = 0;
	SextupoleField = 0;
	SkewSextupoleField = 0;
	OctupoleField = 0;
	SkewOctupoleField = 0;
	
	fringe = 0;
	fringeFactor = 1.0;
	
}

// Copy constructor - be sure to use the copy constructor BLElement(r)
BLCMDgenericsectorbend::BLCMDgenericsectorbend(const BLCMDgenericsectorbend& r) : BLElement(r)
{
	// copy fields one at a time (transfers default values from the
	// default object to this new object).
	angle = r.angle;
	fieldCenterRadius = r.fieldCenterRadius;
	fieldInnerRadius = r.fieldInnerRadius;
	fieldOuterRadius = r.fieldOuterRadius;
	fieldHeight = r.fieldHeight;
	ironInnerRadius = r.ironInnerRadius;
	ironOuterRadius = r.ironOuterRadius;
	ironHeight = r.ironHeight;
	fieldMaterial = r.fieldMaterial;
	fieldColor = r.fieldColor;
	ironMaterial = r.ironMaterial;
	ironColor = r.ironColor;
	kill = r.kill;
	maxStep = r.maxStep;
	fieldTubs = r.fieldTubs;
	ironTubs = r.ironTubs;
	ironSolid = r.ironSolid;
	
	SolenoidalField = r.SolenoidalField;
	DipoleField = r.DipoleField;
	SkewQuadrupoleField = r.SkewQuadrupoleField;
	QuadrupoleField = r.QuadrupoleField;
	SextupoleField = r.SextupoleField;
	SkewSextupoleField = r.SkewSextupoleField;
	OctupoleField = r.OctupoleField;
	SkewOctupoleField = r.SkewOctupoleField;
	
	fringe = r.fringe;
	fringeFactor = r.fringeFactor;
	
}

int BLCMDgenericsectorbend::command(BLArgumentVector& argv, BLArgumentMap& namedArgs)
{
	if(argv.size() != 1) {
		printError("genericsectorbend: Invalid command, must have name");
		return -1;
	}
	
	if(argv[0] == "default") {
		return defaultGenericSectorBend.handleNamedArgs(namedArgs);
	}
	
	BLCMDgenericsectorbend *t = new BLCMDgenericsectorbend(defaultGenericSectorBend);
	t->setName(argv[0]);
	int retval = t->handleNamedArgs(namedArgs);
	
	if(t->maxStep < 0.0) t->maxStep = Param.getDouble("maxStep");
	
	if(!(fabs(t->angle)>0.0 && fabs(t->angle)<=90.0*deg))
		printError("genericsectorbend: must have 0 < |angle| <= 90 degrees.");
	if(!(t->fieldCenterRadius>0 && t->fieldInnerRadius>=0 &&
	     t->fieldOuterRadius>t->fieldInnerRadius && t->fieldHeight>0))
		printError("genericsectorbend: invalid radius or height.");
	if(t->fringe != 0 && (!(t->fringeFactor*t->fieldHeight > 0) ||
	   !std::isfinite(4*t->fringeFactor*t->fieldHeight)))
		printError("genericsectorbend: fringe depth must be positive and finite.");

	// Omit an empty subtraction solid if the iron lies wholly inside
	// the aperture. In particular, all three dimensions can coincide.
	if(t->ironHeight <= t->fieldHeight &&
	   t->ironInnerRadius >= t->fieldInnerRadius &&
	   t->ironOuterRadius <= t->fieldOuterRadius)
		t->ironHeight = 0;
	getMaterial(t->fieldMaterial);
	if(t->ironHeight > 0) {
		if(!(t->ironInnerRadius >= 0 && t->ironOuterRadius > t->ironInnerRadius))
			printError("genericsectorbend: invalid iron radii.");
		getMaterial(t->ironMaterial);
	}
	
	t->print(argv[0]);
	
	return retval;
}

void BLCMDgenericsectorbend::defineNamedArgs()
{
	argDouble(angle,"angle","Angle of bend (degrees).",deg);
	argDouble(fieldCenterRadius,"fieldCenterRadius","Center radius of field (mm).");
	argDouble(fieldInnerRadius,"fieldInnerRadius","Inner radius of field (mm).");
	argDouble(fieldOuterRadius,"fieldOuterRadius","Outer radius of field (mm).");
	argDouble(fieldHeight,"fieldHeight","Height of field (mm).");
	argDouble(ironInnerRadius,"ironInnerRadius","Inner radius of iron (mm).");
	argDouble(ironOuterRadius,"ironOuterRadius","Outer radius of iron (mm).");
	argDouble(ironHeight,"ironHeight","Height of iron (mm), nonpositive omits iron.");
	argString(fieldMaterial,"fieldMaterial","Material of field.");
	argString(fieldColor,"fieldColor","Color of field.");
	argString(ironMaterial,"ironMaterial","Material of iron.");
	argString(ironColor,"ironColor","Color of iron.");
	argDouble(maxStep,"maxStep","The maximum stepsize in the element (mm)");
	argInt(kill,"kill","Set nonzero to kill particles hitting the iron.");
	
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

void BLCMDgenericsectorbend::construct(G4RotationMatrix *relativeRotation,
									   G4ThreeVector relativePosition,
									   G4LogicalVolume *parent,
									   G4String parentName,
									   G4RotationMatrix *parentRotation,
									   G4ThreeVector parentPosition)

{
	G4String thisname = parentName+getName();
	
	// values for right bend (angle <0)
	G4double phi = angle;	// start angle for iron Tubs
	G4double dphi = -angle;	// end-start angle for iron Tubs
	G4double xOffset = -fieldCenterRadius;
	G4RotationMatrix *g4rot = stringToRotationMatrix("X90");
	
	// angle>0 bends to the left
	if(angle >= 0) {
		phi = pi;
		dphi = angle;
		xOffset = fieldCenterRadius;
	}
	
	if(!fieldTubs) {
		fieldTubs = new G4Tubs(thisname+"GenericSectorBendField",
							   fieldInnerRadius,fieldOuterRadius,
							   fieldHeight/2.0,phi,dphi);
	}
	G4Material *mat = getMaterial(fieldMaterial);
	G4LogicalVolume *lvfield = new G4LogicalVolume(fieldTubs,mat,
												   thisname+"LogVol");
	lvfield->SetVisAttributes(getVisAttrib(fieldColor));
	if(maxStep <= 0.0) maxStep = Param.getDouble("maxStep");
	lvfield->SetUserLimits(new G4UserLimits(maxStep));
	
	G4LogicalVolume *lviron = nullptr;
	if(ironHeight > 0) {
		if(!ironTubs)
			ironTubs = new G4Tubs(thisname+"GenericSectorBendIron",
					ironInnerRadius,ironOuterRadius,ironHeight/2,phi,dphi);
		if(!ironSolid)
			ironSolid = BLSectorSolids::makeShell(thisname+"GenericSectorBendSolid",
					ironTubs,fieldTubs,fieldCenterRadius);
		lviron = new G4LogicalVolume(ironSolid,getMaterial(ironMaterial),
					thisname+"LogVol");
		lviron->SetVisAttributes(getVisAttrib(ironColor));
		lviron->SetUserLimits(new G4UserLimits(maxStep));
	}

	// (geant4 rotation convention is backwards from g4beamline)
	if(relativeRotation)
		*g4rot = *g4rot * relativeRotation->inverse();
	
	G4ThreeVector pos(xOffset,0.0,0.0);
	if(relativeRotation)
		pos = *relativeRotation * pos;
	
	pos += relativePosition;
	
	new G4PVPlacement(g4rot,pos,lvfield,thisname,
					  parent,false,0,surfaceCheck);
	if(lviron) {
		G4PVPlacement *pv = new G4PVPlacement(g4rot,pos,lviron,thisname,
						parent,false,0,surfaceCheck);
		if(kill)
			BLManager::getObject()->registerSteppingAction(
					pv,new BLKillTrack(thisname));
	}

	// get globalRotation and globalPosition
	G4RotationMatrix *globalRotation = 0;
	if(relativeRotation && parentRotation) {
		globalRotation =
		new G4RotationMatrix(*parentRotation * *relativeRotation);
	} else if(relativeRotation) {
		globalRotation = relativeRotation;
	} else if(parentRotation) {
		globalRotation = parentRotation;
	}
	G4ThreeVector globalPosition(pos + parentPosition);
	if(parentRotation)
		globalPosition = *parentRotation * pos + parentPosition;
	
	BLCoordinateTransform global2local(globalRotation,globalPosition);
	
	GenericSectorBendField *p = new GenericSectorBendField(global2local,this);
	BLGlobalField::getObject()->addElementField(p);
	
	printf("BLCMDgenericsectorbend::Construct %s parent=%s relZ=%.1f globZ=%.1f\n",
		   thisname.c_str(),parentName.c_str(),relativePosition[2],
		   globalPosition[2]);
}

GenericSectorBendField::GenericSectorBendField(BLCoordinateTransform& _global2local,
											   BLCMDgenericsectorbend *bend)
: BLElementField(), global2local(), rotation(),
  sector(bend->angle,bend->fieldInnerRadius,bend->fieldOuterRadius,bend->fieldHeight),
  enge_Dipole(ENGE_BEND), enge_Quad(ENGE_QUAD), enge_Sext(ENGE_QUAD)
// Use ENGE_QUAD for sextupole, for lack of anything better.
{
	global2local = _global2local;
	
	//// Added by Bao/////////////////////////////
	SolenoidalField = &bend->SolenoidalField;
	DipoleField = &bend->DipoleField;
	QuadrupoleField = &bend->QuadrupoleField;
	SkewQuadrupoleField = &bend->SkewQuadrupoleField;
	SextupoleField = &bend->SextupoleField;
	SkewSextupoleField = &bend->SkewSextupoleField;
	OctupoleField = &bend->OctupoleField;
	SkewOctupoleField = &bend->SkewOctupoleField;
	
	fieldRadius = bend->fieldCenterRadius;
	fringeDepth = bend->fringeFactor * bend->fieldHeight;
	fringeMaxZ = 0.0;
	if(bend->fringe != 0) {
		// With the nearest-end approximation a nonzero derivative at
		// the centre reverses sign there. A new profile needs magnet data.
		const double mid = -0.5*sector.angle*fieldRadius/fringeDepth;
		if(1-enge_Dipole(mid) > FRINGE_ACCURACY || 1-enge_Quad(mid) > FRINGE_ACCURACY)
			G4Exception("genericsectorbend","Overlapping end fields",JustWarning,
				"The nearest-end approximation can give a discontinuous longitudinal field "
				"at mid-bend. Use a field map for a short magnet.");
		if(*SolenoidalField != 0.0)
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
	rotation = global2local.getRotation().inverse();
	sector.setBounds(*this,global2local,fringeMaxZ);
}

void GenericSectorBendField::addFieldValue(const G4double point[4], G4double field[6]) const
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

	const double bs = offset == 0.0 ? *SolenoidalField : 0.0;
	G4double b0=*DipoleField;	//Dipole
	G4double b1=*QuadrupoleField;	//Quadrupole
	G4double a1=*SkewQuadrupoleField;	//Skew Quadrupole
	G4double b2=*SextupoleField;	//Sextupole
	G4double a2=*SkewSextupoleField;	//Sextupole rotated
	G4double b3=*OctupoleField;	//Octupole
	G4double a3=*SkewOctupoleField;	//Octupole rotated
	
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
		const double sext1 = enge_Sext.prime(u)*ds;
		a2_prime = a2*sext1;
		b2_prime = b2*sext1;
		b0 *= enge_Dipole(u);
		const double quad = enge_Quad(u), sext = enge_Sext(u);
		a1 *= quad;
		b1 *= quad;
		a2 *= sext;
		b2 *= sext;
		a3 *= sext;
		b3 *= sext;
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
