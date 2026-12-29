// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	BLEvaluator.hh

#ifndef BLEVALUATOR_HH
#define BLEVALUATOR_HH

#include <stdio.h>
#include <math.h>
#include <string.h>
#include <limits>
#include "CLHEP/Evaluator/Evaluator.h"

#ifndef NO_GEANT4	// for testing basic functionality
#include "G4Track.hh"
#include "G4RunManager.hh"
#include "G4Event.hh"
#include "BLCoordinates.hh"
#include "BLGlobalField.hh"
#include "BLAssert.hh"
#include "CLHEP/Units/SystemOfUnits.h"
using namespace CLHEP;
#else
#include <assert.h>
#define BLAssert(expr) assert(expr)
#endif

/** class BLEvaluator implements an expression evaluator.
 *
 *	Uses HepTool::Evaluator, but fixes up a few minor bugs:
 *		automatically calls setStdMath()
 *		adds floor(x), ceil(x), if(test,trueVal,falseVal)
 *		leaves unary signs and signed exponents to CLHEP
 *
 *	NOTE: This is expensive, and should not be used during tracking unless
 *	unavoidable.
 *
 *	This class is entirely inline, no .cc file is used.
 **/
class BLEvaluator : public HepTool::Evaluator {
static double iffunc(double condition, double truevalue, double falsevalue) {
	return condition ? truevalue : falsevalue; }
public:
	/// Constructor
	BLEvaluator() : HepTool::Evaluator() {
		setSystemOfUnits(1.e+3, 1./1.60217733e-25, 1.e+9,
				1./1.60217733e-10, 1.0, 1.0, 1.0);
		setStdMath();
		setFunction("floor",floor);
		setFunction("ceil",ceil);
		setFunction("if",iffunc);
	}

	/// evaluate() will evaluate the expression.
	/// returns NAN if the expression is not valid (use either isOK() or
	/// std::isnan(double) from <cmath> to check).
	double evaluate(const char *e) {
		double v = HepTool::Evaluator::evaluate(e ? e : "");
		if(status() != OK) v = std::numeric_limits<double>::quiet_NaN();
		return v;
	}

	/// isOK() returns true if the previous call to evaluate() succeeded.
	bool isOK() { return status() == OK; }

#ifndef NO_GEANT4
	/// setTrackVariables() defines variables in the evaluator
	/// corresponding to the usual track variables. These can then
	/// be used in expressions.
	void setTrackVariables(const G4Track *track, BLCoordinateType coordType,
					G4String suffix="", bool fields=false) {
		G4RunManager* runmgr = G4RunManager::GetRunManager();
		const G4Event* event = runmgr->GetCurrentEvent();
		int evId = event->GetEventID();
		G4ThreeVector position = track->GetPosition();
		G4double time = track->GetGlobalTime();
		G4ThreeVector momentum = track->GetMomentum();

		// get B and E fields
		G4ThreeVector B, E;
		if(fields) {
			G4double point[4], field[6];
			point[0] = position[0];
			point[1] = position[1];
			point[2] = position[2];
			point[3] = time;
			BLGlobalField::getObject()->GetFieldValue(point,field);
			B = G4ThreeVector(field[0],field[1],field[2]);
			E = G4ThreeVector(field[3],field[4],field[5]);
		}

		// transform to desired coordinates, if available
		BLCoordinates *c = (BLCoordinates *)track->GetUserInformation();
		if(c && c->isValid()) {
			c->getCoords(coordType,position);
			momentum = c->getRotation() * momentum;
			B = c->getRotation() * B;
			E = c->getRotation() * E;
		}
		setVariable((G4String("x")+suffix).c_str(), position[0]/mm);
		setVariable((G4String("y")+suffix).c_str(), position[1]/mm);
		setVariable((G4String("z")+suffix).c_str(), position[2]/mm);
		setVariable((G4String("Px")+suffix).c_str(), momentum[0]/MeV);
		setVariable((G4String("Py")+suffix).c_str(), momentum[1]/MeV);
		setVariable((G4String("Pz")+suffix).c_str(), momentum[2]/MeV);
		setVariable((G4String("t")+suffix).c_str(), time/ns);
		setVariable((G4String("PDGid")+suffix).c_str(), track->GetDefinition()->GetPDGEncoding());
		setVariable((G4String("EventID")+suffix).c_str(), evId);
		setVariable((G4String("TrackID")+suffix).c_str(), 
				BLManager::getObject()->
				    getExternalTrackID(track));
		setVariable((G4String("ParentID")+suffix).c_str(),
				BLManager::getObject()->
				    getExternalParentID(track));
		setVariable((G4String("wt")+suffix).c_str(),track->GetWeight());
		if(fields) {
			setVariable((G4String("Bx")+suffix).c_str(),B[0]/tesla);
			setVariable((G4String("By")+suffix).c_str(),B[1]/tesla);
			setVariable((G4String("Bz")+suffix).c_str(),B[2]/tesla);
			setVariable((G4String("Ex")+suffix).c_str(),
							E[0]/(megavolt/meter));
			setVariable((G4String("Ey")+suffix).c_str(),
							E[1]/(megavolt/meter));
			setVariable((G4String("Ez")+suffix).c_str(),
							E[2]/(megavolt/meter));
		}
	}
#endif // NO_GEANT4
};

#endif // BLEVALUATOR_HH
