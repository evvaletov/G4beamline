// BLSectorBend.cc, 28 December 2026
// Extracted and revised from the two G4beamline 3.08 sector commands.
// Copyright (C) 2002-2013 by Tom Roberts, all rights reserved.
// SPDX-License-Identifier: GPL-2.0-or-later

#include "BLSectorBend.hh"
#include "BLGlobalField.hh"
#include "BLKillTrack.hh"
#include "BLManager.hh"
#include "BLParam.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4UserLimits.hh"

int BLSectorBend::command(BLArgumentVector &argv, BLArgumentMap &namedArgs)
{
	if(argv.size() != 1 || argv[0].empty()) {
		printError("%s: one name is required",commandName().c_str());
		return -1;
	}
	if(argv[0] == "default") return handleNamedArgs(namedArgs);

	const int errors = getErrorCount();
	auto *bend = clone();
	bend->setName(argv[0]);
	int status = bend->handleNamedArgs(namedArgs);
	if(namedArgs.empty()) bend->argChanged();  // all arguments inherited
	if(getErrorCount() != errors) return -1;
	bend->print(argv[0]);
	return status;
}

void BLSectorBend::defineNamedArgs()
{
	argDouble(angle,"angle","Angle of bend (degrees).",deg);
	argDouble(fieldCenterRadius,"fieldCenterRadius","Center radius of field (mm).");
	argDouble(fieldInnerRadius,"fieldInnerRadius","Inner radius of field (mm).");
	argDouble(fieldOuterRadius,"fieldOuterRadius","Outer radius of field (mm).");
	argDouble(fieldHeight,"fieldHeight","Full height of field (mm).");
	argDouble(ironInnerRadius,"ironInnerRadius","Inner radius of iron (mm).");
	argDouble(ironOuterRadius,"ironOuterRadius","Outer radius of iron (mm).");
	argDouble(ironHeight,"ironHeight","Full height of iron (mm), nonpositive omits iron.");
	argString(fieldMaterial,"fieldMaterial","Material of field.");
	argString(fieldColor,"fieldColor","Color of field.");
	argString(ironMaterial,"ironMaterial","Material of iron.");
	argString(ironColor,"ironColor","Color of iron.");
	argDouble(maxStep,"maxStep","The maximum stepsize in the element (mm)");
	argInt(kill,"kill","Set nonzero to kill particles hitting the iron.");
}

const char *BLSectorBend::inputError() const
{
	if(!(std::abs(angle)>0 && std::abs(angle)<=90*deg))
		return "must have 0 < |angle| <= 90 degrees.";
	if(!(fieldCenterRadius>0 && fieldInnerRadius>=0 &&
	     fieldOuterRadius>fieldInnerRadius && fieldHeight>0) ||
	   !std::isfinite(fieldCenterRadius) || !std::isfinite(fieldOuterRadius) ||
	   !std::isfinite(fieldHeight))
		return "invalid radius or height.";
	if(!std::isfinite(ironHeight) || (ironHeight>0 &&
	   (!(ironInnerRadius>=0 && ironOuterRadius>ironInnerRadius) ||
	    !std::isfinite(ironOuterRadius))))
		return "invalid iron radii or height.";
	const auto *tol = G4GeometryTolerance::GetInstance();
	if(std::abs(angle) <= tol->GetAngularTolerance())
		return "angle below Geant4 geometry resolution.";
	auto tooThin = [tol](double inner, double outer, double height) {
		return outer-inner <= tol->GetRadialTolerance() ||
		       height <= tol->GetSurfaceTolerance();
	};
	if(tooThin(fieldInnerRadius,fieldOuterRadius,fieldHeight) ||
	   (ironHeight>0 && tooThin(ironInnerRadius,ironOuterRadius,ironHeight)))
		return "sector thickness below Geant4 geometry resolution.";
	if(!std::isfinite(maxStep)) return "invalid maximum step.";
	return fieldError();
}

void BLSectorBend::argChanged()
{
	// BLCommand calls this after a definition and BLCMDplace calls it
	// after the last override on a clone. Defaults may be incomplete.
	if(getName().empty()) return;
	fieldTubs = ironTubs = nullptr;
	ironSolid = nullptr;
	if(const char *error = inputError()) {
		printError("%s: %s",commandName().c_str(),error);
		return;
	}
	if(maxStep <= 0) maxStep = Param.getDouble("maxStep");
	if(!openAperture) getMaterial(fieldMaterial);
	if(hasIron()) getMaterial(ironMaterial);
}

bool BLSectorBend::hasIron() const
{
	// A body wholly within the aperture leaves an empty subtraction.
	// Retain the dimensions since a place override may change the bore.
	const auto *tol = G4GeometryTolerance::GetInstance();
	const double dr = tol->GetRadialTolerance();
	return ironHeight > 0 && (ironHeight/2 > fieldHeight/2+tol->GetSurfaceTolerance() ||
		ironInnerRadius < fieldInnerRadius-dr || ironOuterRadius > fieldOuterRadius+dr);
}

G4double BLSectorBend::getLength()
{
	const double outer = hasIron() ? std::max(fieldOuterRadius,ironOuterRadius)
	                               : fieldOuterRadius;
	return 2*outer*std::sin(std::abs(angle));
}

G4double BLSectorBend::getWidth()
{
	const double field = BLSectorSolids::width(angle,fieldCenterRadius,
	                                          fieldInnerRadius,fieldOuterRadius);
	if(!hasIron()) return field;
	return std::max(field,BLSectorSolids::width(angle,fieldCenterRadius,
	                                           ironInnerRadius,ironOuterRadius));
}

G4double BLSectorBend::getHeight()
{
	return std::max(fieldHeight,ironHeight);
}

G4ThreeVector BLSectorBend::getSurveyPoint(int index)
{
	if(index == 0) return G4ThreeVector();
	if(index != 1) throw "BLSectorBend: invalid survey point";
	const double s = std::sin(angle/2);
	return G4ThreeVector(std::copysign(fieldCenterRadius*(2*s*s),angle),0,
	                     fieldCenterRadius*std::sin(std::abs(angle)));
}

BLSectorSolids BLSectorBend::solids() const
{
	return BLSectorSolids(angle,fieldCenterRadius,fieldTubs,
	                     ironTubs,ironSolid,openAperture != 0);
}

bool BLSectorBend::isOutside(G4ThreeVector &local, G4double tolerance)
{
	return solids().outside(local,tolerance);
}

void BLSectorBend::generatePoints(int npoints, std::vector<G4ThreeVector> &v)
{
	solids().sample(*this,npoints,v);
}

void BLSectorBend::construct(G4RotationMatrix *relativeRotation, G4ThreeVector relativePosition,
                            G4LogicalVolume *parent, G4String parentName,
                            G4RotationMatrix *parentRotation, G4ThreeVector parentPosition)
{
	G4String name = parentName+getName();
	const double phi = angle > 0 ? pi : angle;
	if(!fieldTubs)
		fieldTubs = new G4Tubs(name+"Field",fieldInnerRadius,fieldOuterRadius,
		                       fieldHeight/2,phi,std::abs(angle));
	if(hasIron() && !ironTubs) {
		ironTubs = new G4Tubs(name+"Iron",ironInnerRadius,ironOuterRadius,
		                      ironHeight/2,phi,std::abs(angle));
		ironSolid = BLSectorSolids::makeShell(name+"Solid",ironTubs,fieldTubs);
	}

	// The tube origin is the centre of curvature. Geant4 takes the
	// inverse placement rotation, from parent to tube coordinates.
	G4ThreeVector offset(std::copysign(fieldCenterRadius,angle),0,0);
	if(relativeRotation) offset = *relativeRotation * offset;
	const G4ThreeVector centre = relativePosition+offset;
	if(!openAperture || ironSolid) {
		auto *toTube = stringToRotationMatrix("X90");
		if(relativeRotation) *toTube = *toTube * relativeRotation->inverse();
		auto place = [&](G4VSolid *solid, const G4String &material, const G4String &color) {
			auto *volume = new G4LogicalVolume(solid,getMaterial(material),name+"LogVol");
			volume->SetVisAttributes(getVisAttrib(color));
			volume->SetUserLimits(new G4UserLimits(maxStep));
			return new G4PVPlacement(toTube,centre,volume,name,parent,false,0,surfaceCheck);
		};
		if(!openAperture) place(fieldTubs,fieldMaterial,fieldColor);
		if(ironSolid) {
			auto *iron = place(ironSolid,ironMaterial,ironColor);
			if(kill) BLManager::getObject()->registerSteppingAction(iron,new BLKillTrack(name));
		}
	}
	const BLCoordinateTransform enclosing(parentRotation,parentPosition);
	BLCoordinateTransform frame(relativeRotation,centre);
	frame.apply(enclosing);
	BLGlobalField::getObject()->addElementField(makeField(frame));
	G4ThreeVector entrance;
	enclosing.getGlobal(relativePosition,entrance);
	printf("BLCMD%s::Construct %s parent=%s relZ=%.1f globZ=%.1f\n",
	       commandName().c_str(),name.c_str(),parentName.c_str(),
	       relativePosition[2],entrance[2]);
}
