// BLSectorBend.hh, 28 December 2026
// SPDX-License-Identifier: GPL-2.0-or-later
// Shared geometry of the ideal and generic sector commands in G4beamline.
#ifndef BLSECTORBEND_HH
#define BLSECTORBEND_HH

#include "BLElement.hh"
#include "BLSectorGeometry.hh"
#include "BLSectorSolids.hh"

/// The two commands differ in the magnetic field. Their argument checks,
/// solids, placement, survey and overlap tests use the same geometry.
class BLSectorBend : public BLElement {
	G4double ironInnerRadius = 0, ironOuterRadius = 0, ironHeight = 0;
	G4String fieldMaterial = "Vacuum", fieldColor;
	G4String ironMaterial = "Fe", ironColor;
	G4int kill = 0;
	G4double maxStep = -1;

	// Geant4 owns the solids. A clone can change the layout before placement.
	G4Tubs *fieldTubs = nullptr;
	G4Tubs *ironTubs = nullptr;
	G4VSolid *ironSolid = nullptr;

	bool hasIron() const;
	const char *inputError() const;
	BLSectorSolids solids() const;

protected:
	G4double angle = 0, fieldCenterRadius = 0;
	G4double fieldInnerRadius = 0, fieldOuterRadius = 0, fieldHeight = 0;
	G4int openAperture = 0;  // exposed only by idealsectorbend

	virtual const char *fieldError() const = 0;
	virtual BLElementField *makeField(const BLCoordinateTransform &frame) const = 0;
public:
	BLSectorBend *clone() override = 0;
	int command(BLArgumentVector &argv, BLArgumentMap &namedArgs) override;
	void defineNamedArgs() override;
	void argChanged() override;
	G4bool isOK() override { return inputError() == nullptr; }

	G4double getLength() override;
	G4double getWidth() override;
	G4double getHeight() override;
	G4ThreeVector getSurveyPoint(int index) override;
	bool isOutside(G4ThreeVector &local, G4double tolerance) override;
	void generatePoints(int npoints, std::vector<G4ThreeVector> &v) override;
	void construct(G4RotationMatrix *relativeRotation, G4ThreeVector relativePosition,
	               G4LogicalVolume *parent, G4String parentName,
	               G4RotationMatrix *parentRotation, G4ThreeVector parentPosition) override;
};
#endif
