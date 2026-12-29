// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	BLFieldMap.cc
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


#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <string>
#include <limits>
#include <cerrno>
#include <iterator>
#include <initializer_list>
#include <utility>
#include <vector>
#include <string.h>
#include <ctype.h>

#include "G4ElectroMagneticField.hh"

#include "BLAssert.hh"
#include "BLFieldMap.hh"
#include "BLCommand.hh"		// command-parsing routines only
#include "BTSpline1D.hh"

/**	class InputFile handles input file I/O 
 **/
class InputFile {
	std::ifstream in;
	G4String name;
	std::string buffer;
	size_t maxline;
	int lineno;
	bool repeatline;
	bool failed = false;
public:
	InputFile(G4String filename, G4int _maxline=1024) : in(), name() {
		name = filename;
		in.open(name.c_str());
		setMaxline(_maxline);
		lineno = 0;
		repeatline = false;
	}
	const char *filename() { return name.c_str(); }
	bool good() { return in.good(); }
	bool error() const { return failed; }
	int linenumber() { return lineno; }
	char *getline() {		// skips blank lines and comments
		if(repeatline) {
			repeatline = false;
			return buffer.data();
		}
		// Grow with the actual lines. A large declared limit need not
		// reserve a correspondingly large buffer for a short point row.
		while(std::getline(in,buffer)) {
			++lineno;
			if(buffer.size() >= maxline || buffer.find('\0') != std::string::npos) {
				BLCommand::printError("BLFieldMap line %d unreadable or too long",lineno);
				failed = true;
				return nullptr;
			}
			const size_t indent = strspn(buffer.c_str()," \t\r");
			if(indent) buffer.erase(0,indent);
			if(buffer.empty() || buffer[0] == '#') continue;
			if(buffer[0] != '*') return buffer.data();
			printf("%s\n",buffer.c_str());
		}
		if(in.bad() || !in.eof()) {
			BLCommand::printError("BLFieldMap read error after line %d",lineno);
			failed = true;
		}
		return nullptr;
	}
	void setMaxline(int size) { maxline = size; }
	void repeatLine() { repeatline = true; }
};

/**	class FieldMapImpl -- base class for a FieldMap implementation
 **/
class FieldMapImpl {
public:
	FieldMapImpl() { }
	virtual ~FieldMapImpl() { }
	virtual void getFieldValue(const G4double local[4], G4double field[6])
								const = 0;
	virtual bool handleCommand(InputFile &in, BLArgumentVector &argv,
			BLArgumentMap &namedArgs) = 0;
	virtual void getBoundingPoint(int i, G4double point[4]) = 0;
	virtual bool valid(int minPoints=2) const = 0;
	virtual bool hasB() = 0;
	virtual bool hasE() = 0;
	bool readBlock(InputFile &in, float *&values, int nRows, int nCols,
							G4double units);
	virtual bool writeFile(FILE *f) = 0;
};

/**	class GridImpl -- class for a Grid FieldMap implementation
 **/
class GridImpl : public FieldMapImpl {
	G4int nX;
	G4int nY;
	G4int nZ;
	G4double dX;
	G4double dY;
	G4double dZ;
	G4double X0;
	G4double Y0;
	G4double Z0;
	G4double tolerance;
	float *mapBx;
	float *mapBy;
	float *mapBz;
	float *mapEx;
	float *mapEy;
	float *mapEz;
	bool extendX;
	bool extendY;
	bool extendZ;
	int extendXbits;
	int extendYbits;
	int extendZbits;
public:
	GridImpl(BLArgumentVector &argv, BLArgumentMap &namedArgs);
	~GridImpl();
	bool valid(int minPoints=2) const override;
	void getFieldValue(const G4double local[4], G4double field[6]) const;
	bool handleCommand(InputFile &in, BLArgumentVector &argv,
			BLArgumentMap &namedArgs);
	virtual void getBoundingPoint(int i, G4double point[4]);
	virtual bool hasB() { return mapBx!=0 || mapBy!=0 || mapBz!=0; }
	virtual bool hasE() { return mapEx!=0 || mapEy!=0 || mapEz!=0; }
	bool setField(G4double X, G4double Y, G4double Z, G4double Bx,
		G4double By, G4double Bz, G4double Ex, G4double Ey,
		G4double Ez, int linenumber);
	virtual bool writeFile(FILE *f);
};

/**	class CylinderImpl -- class for a Cylinder FieldMap implementation
 **/
class CylinderImpl : public FieldMapImpl {
	G4int nR;
	G4int nZ;
	G4double dR;
	G4double dZ;
	G4double Z0;
	G4double tolerance;
	float *mapBz;
	float *mapBr;
	float *mapBphi;
	float *mapEr;
	float *mapEz;
	bool extendZ;
	int extendZbits;
public:
	CylinderImpl(BLArgumentVector &argv, BLArgumentMap &namedArgs);
	~CylinderImpl();
	bool valid(int minPoints=2) const override;
	void getFieldValue(const G4double local[4], G4double field[6]) const;
	bool handleCommand(InputFile &in, BLArgumentVector &argv,
			BLArgumentMap &namedArgs);
	virtual void getBoundingPoint(int i, G4double point[4]);
	virtual bool hasB() { return mapBz != 0 || mapBr != 0 || mapBphi != 0; }
	virtual bool hasE() { return mapEz != 0 || mapEr != 0; }
	bool setField(G4double R, G4double Z, G4double Bz, G4double Br,
		G4double Bphi, G4double Er, G4double Ez, int linenumber);
	virtual bool writeFile(FILE *f);
};

/**	class TimeImpl -- class implementation of a time dependence.
 */
class TimeImpl {
	BTSpline1D B;
	BTSpline1D E;
	std::vector<G4double> times;
	G4double tMin;
	G4double tMax;
	G4double period;
public:
	/// Constructor.
	/// n is # points in the arrays, t[] is the list of time values (ns),
	/// b[] and e[] are the factors for B field and E field.
	/// t[], b[], and e[] are copied so the caller can
	/// delete them after calling this routine.
	TimeImpl(int n, G4double t[], G4double b[], G4double e[]=0) :
						B(n,t,b), E(n,t,(e?e:b)), times(t,t+n) {
		tMin = t[0];
		tMax = t[n-1];
		period = -1.0;
	}
	void setPeriod(G4double v) { period = v; }
	void writeFile(FILE *f) const {
		if(period > 0.0) fprintf(f,"time period=%.17g\n",period);
		else fprintf(f,"time\n");
		for(double t : times)
			fprintf(f,"%.17g %.17g %.17g\n",t,B(t),E(t));
	}
	G4double argument(G4double t) const {
		if(period <= 0.0) return std::clamp(t,tMin,tMax);
		t = std::fmod(t,period);
		if(t < 0.0) t += period;
		return t < period ? t : 0.0;
	}
	G4double factorB(G4double t) { return B(argument(t)); }
	G4double factorE(G4double t) { return E(argument(t)); }
	static TimeImpl *readTime(InputFile &in, BLArgumentVector argv,
						BLArgumentMap namedArgs);
};

/// argDouble handles an argument with a value of G4double
static void argDouble(G4double &var, const char *name, BLArgumentMap &namedArgs)
{
	if(namedArgs.count(name) == 0) return;
	char *q;
	const char *p=namedArgs[name].c_str();
	G4double v = strtod(p,&q);
	if(p == q || *q != '\0' || !std::isfinite(v)) {
		BLCommand::printError("Invalid value for '%s' in BLFieldMap",
								name);
		return;
	}
	var = v;
}


/// argInt handles an argument with a value of G4int
static void argInt(G4int &var, const char *name, BLArgumentMap &namedArgs)
{
	if(namedArgs.count(name) == 0) return;
	char *q;
	const char *p=namedArgs[name].c_str();
	errno = 0;
	long v = strtol(p,&q,10);
	if(p == q || *q != '\0' || errno == ERANGE || v < INT_MIN || v > INT_MAX) {
		BLCommand::printError("Invalid value for '%s' in BLFieldMap",
								name);
		return;
	}
	var = v;
}

/// d2string converts a double to a G4String
static G4String d2string(G4double v)
{
	char tmp[32];
	sprintf(tmp,"%.17g",v);
	return G4String(tmp);
}

/// i2string converts an int to a G4String
static G4String i2string(int v)
{
	char tmp[32];
	sprintf(tmp,"%d",v);
	return G4String(tmp);
}

BLFieldMap::BLFieldMap() = default;
BLFieldMap::~BLFieldMap() = default;
BLFieldMap &BLFieldMap::operator=(BLFieldMap &&) = default;

void BLFieldMap::getFieldValue(const G4double local[4], G4double field[6],
                        G4double _current, G4double _gradient)
{
	if(!impl)
		throw "BLFieldMap::getFieldValue called, no implementation";

	G4double thisField[6];
	impl->getFieldValue(local,thisField);
	G4double timeB=1.0, timeE=1.0;
	if(time) {
		timeB = time->factorB(local[3]);
		timeE = time->factorE(local[3]);
	}
	field[0] = thisField[0] * normB * timeB * _current/current;
	field[1] = thisField[1] * normB * timeB * _current/current;
	field[2] = thisField[2] * normB * timeB * _current/current;
	field[3] = thisField[3] * normE * timeE * _gradient/gradient;
	field[4] = thisField[4] * normE * timeE * _gradient/gradient;
	field[5] = thisField[5] * normE * timeE * _gradient/gradient;
}

//KBB-8mar11: - avoid rescaling & time dependence (used in BLCMDpillbox)
//              current,gradient just a scaling (default=1)
void BLFieldMap::getFieldValueNoTimeNoScale(const G4double local[4], G4double field[6])
{
	if(!impl)
		throw "BLFieldMap::getFieldValueNoTimeNoScale called, no implementation";

	impl->getFieldValue(local,field);
}

bool BLFieldMap::readFile(G4String filename)
{
	BLFieldMap next;
	if(!next.load(filename)) return false;
	*this = std::move(next);
	return true;
}

// A misspelled name can otherwise select a default spacing or scale.
static bool known(const BLArgumentMap &args, std::initializer_list<const char *> keys)
{
	for(const auto &arg : args)
		if(std::find(keys.begin(),keys.end(),arg.first) == keys.end())
			return false;
	return true;
}

bool BLFieldMap::load(const G4String &filename)
{
	InputFile in(filename,maxline);
	if(!in.good()) {
		BLCommand::printError("BLFieldMap Cannot open file '%.512s'",
				in.filename());
		return false;
	}
	printf("BLFieldMap: reading file '%s'\n",in.filename());

	const int errors = BLCommand::getErrorCount();
	bool retval = true;
	bool points = false, blocks = false;
	char *line;
	while((line=in.getline()) != 0) {
		BLArgumentVector argv;
		BLArgumentMap namedArgs;
		if(BLCommand::parseArgs(line,argv,namedArgs) < 0 || argv.empty())
			goto invalid;
		if(argv[0] == "require") {
			if(argv.size() != 2 || argv[1] != "Bphi" || !namedArgs.empty())
				goto invalid;
			continue;
		}
		// Some maps reproduce the manual's optional brackets literally.
		if(argv[0] == "time" && argv.size() == 2 && namedArgs.empty() &&
		   argv[1].compare(0,8,"[period=") == 0 && argv[1].back() == ']') {
			namedArgs["period"] = argv[1].substr(8,argv[1].size()-9);
			argv.pop_back();
		}
		if(argv.size() != 1) goto invalid;
		if(argv[0] == "param") {
			if(!known(namedArgs,{"maxline","current","gradient","normB","normE"}))
				goto invalid;
			argInt(maxline,"maxline",namedArgs);
			argDouble(current,"current",namedArgs);
			argDouble(gradient,"gradient",namedArgs);
			argDouble(normB,"normB",namedArgs);
			argDouble(normE,"normE",namedArgs);
			if(BLCommand::getErrorCount() != errors || maxline < 80 ||
			   current == 0 || gradient == 0) goto invalid;
			in.setMaxline(maxline);
		} else if(argv[0] == "grid") {
			if(impl || !known(namedArgs,{"X0","Y0","Z0","nX","nY","nZ",
			                            "dX","dY","dZ","tolerance"})) goto invalid;
			impl = std::make_unique<GridImpl>(argv,namedArgs);
			if(BLCommand::getErrorCount() != errors || !impl->valid()) goto invalid;
		} else if(argv[0] == "cylinder") {
			if(impl || !known(namedArgs,{"Z0","nR","nZ","dR","dZ","tolerance"}))
				goto invalid;
			impl = std::make_unique<CylinderImpl>(argv,namedArgs);
			if(BLCommand::getErrorCount() != errors || !impl->valid()) goto invalid;
		} else if(argv[0] == "time") {
			if(time || !known(namedArgs,{"period"})) goto invalid;
			time.reset(TimeImpl::readTime(in,argv,namedArgs));
			if(!time) goto invalid;
		} else if(impl) {
			// Point rows define every component, including implicit zeros.
			// Combining them with blocks would silently overwrite values.
			if(argv[0] == "data") {
				if(points || blocks) goto invalid;
				points = true;
			} else if(argv[0] != "extendX" && argv[0] != "extendY" &&
			          argv[0] != "extendZ") {
				if(points || !namedArgs.empty()) goto invalid;
				blocks = true;
			}
			if(!impl->handleCommand(in,argv,namedArgs))
				goto invalid;
		} else {
invalid:		BLCommand::printError("BLFieldMap file '%.512s' line %d invalid command '%.128s'\n",
					in.filename(),in.linenumber(),
					argv.empty() ? "" : argv[0].c_str());
			retval = false;
			break;
		}
	}
	if(retval && !impl)
		BLCommand::printError("BLFieldMap: missing grid or cylinder command");
	return retval && impl && !in.error() && errors == BLCommand::getErrorCount();
}


void BLFieldMap::getBoundingPoint(int i, G4double point[4])
{
	if(!impl) throw "BLFieldMap::getBoundingPoint called, no implementation";
	impl->getBoundingPoint(i,point);
}

bool BLFieldMap::hasB()
{
	return impl && impl->hasB();
}

bool BLFieldMap::hasE()
{
	return impl && impl->hasE();
}


// Read a row once. A comma may replace the whitespace between numbers.
// An unreadable suffix must not turn a seven-column row into a legacy one.
static int readValues(const char *p, double *values, int capacity)
{
	int count = 0;
	while(true) {
		p += strspn(p," \t\r");
		if(*p == '\0' || *p == '#') return count;
		if(count == capacity) return -1;
		char *end = nullptr;
		double v = strtod(p,&end);
		if(end == p || !std::isfinite(v)) return -1;
		values[count++] = v;
		if(*end && !strchr(" ,\t\r#",*end)) return -1;
		p = end + strspn(end," \t\r");
		if(*p == ',') {
			++p;
			p += strspn(p," \t\r");
			if(!*p || *p == '#') return -1;
		}
	}
}

TimeImpl *TimeImpl::readTime(InputFile &in, BLArgumentVector argv,
						BLArgumentMap namedArgs)
{
	G4double period=-1.0;
	argDouble(period,"period",namedArgs);
	if(namedArgs.count("period") && !(period > 0.0)) return nullptr;

	std::vector<G4double> T;
	std::vector<G4double> B;
	std::vector<G4double> E;

	char *line;
	while((line=in.getline()) != 0) {
		if(isalpha(static_cast<unsigned char>(line[0]))) {
			in.repeatLine();
			break;
		}
		double v[3];
		int n = readValues(line,v,3);
		if(n < 2) return nullptr;
		double t = v[0], b = v[1], e = n == 3 ? v[2] : b;
		if(!T.empty() && t <= T.back()) return nullptr;
		T.push_back(t);
		B.push_back(b);
		E.push_back(e);
	}

	if(T.size() >= 2 && T.size() <= INT_MAX &&
	   (period < 0 || (T.front() <= 0 && T.back() >= period))) {
		TimeImpl *impl =
			new TimeImpl(T.size(),&T[0],&B[0],&E[0]);
		impl->setPeriod(period);
		return impl;
	}

	return 0;
}

// Only the field components are stored as floats, in Geant4 units.
// Coordinates and time profiles retain double precision.
static bool fitsComponent(double value)
{
	return std::isfinite(value) && std::abs(value) <= std::numeric_limits<float>::max();
}

bool FieldMapImpl::readBlock(InputFile &in, float *&values, int nRows, int nCols,
                             G4double units)
{
	if(values) return false;
	values = new float[nRows*nCols]();
	std::vector<double> row(nCols);
	for(int j=0; j<nRows; ++j) {
		const char *line = in.getline();
		if(!line) return false;
		int n = readValues(line,row.data(),nCols);
		if(n <= 0) return false;
		// A short row has implicit zeroes on the right, never on the left.
		for(int i=0; i<n; ++i) {
			const double value = row[i]*units;
			if(!fitsComponent(value)) return false;
			values[j*nCols+i] = value;
		}
	}
	return true;
}

// The time profile is independent of the sampled spatial field.
void BLFieldMap::replaceSpatial(std::unique_ptr<FieldMapImpl> sampled)
{
	impl = std::move(sampled);
	current = gradient = normB = normE = 1.0;
}

bool BLFieldMap::createGridMap(G4double X0, G4double Y0, G4double Z0, 
	G4double dX, G4double dY, G4double dZ, int nX, int nY, int nZ,
	G4ElectroMagneticField *emField)
{
	BLArgumentVector argv;
	BLArgumentMap args;
	args["X0"] = d2string(X0);
	args["Y0"] = d2string(Y0);
	args["Z0"] = d2string(Z0);
	args["dX"] = d2string(dX);
	args["dY"] = d2string(dY);
	args["dZ"] = d2string(dZ);
	args["nX"] = i2string(nX);
	args["nY"] = i2string(nY);
	args["nZ"] = i2string(nZ);

	auto grid = std::make_unique<GridImpl>(argv,args);
	// printfield permits a single plane for output, e.g. test088.
	if(!grid->valid(1) || !emField) return false;

	G4double pos[4], field[6];
	pos[3] = 0.0;
	for(int i=0; i<nX; ++i) {
		pos[0] = X0 + i*dX;
		for(int j=0; j<nY; ++j) {
			pos[1] = Y0 + j*dY;
			for(int k=0; k<nZ; ++k) {
				pos[2] = Z0 + k*dZ;
				std::fill_n(field,6,0.0);
				emField->GetFieldValue(pos,field);
				if(!grid->setField(pos[0],pos[1],pos[2],
					    field[0],field[1],field[2],
					    field[3],field[4],field[5],0))
					return false;
			}
		}
	}

	replaceSpatial(std::move(grid));
	return true;
}

bool BLFieldMap::createCylinderMap(G4double Z0, G4double dR,  G4double dZ,
	int nR, int nZ, G4ElectroMagneticField *emField)
{
	BLArgumentVector argv;
	BLArgumentMap args;
	args["Z0"] = d2string(Z0);
	args["dR"] = d2string(dR);
	args["dZ"] = d2string(dZ);
	args["nR"] = i2string(nR);
	args["nZ"] = i2string(nZ);

	auto cyl = std::make_unique<CylinderImpl>(argv,args);
	// printfield permits a single plane for output, e.g. test088.
	if(!cyl->valid(1) || !emField) return false;

	// use the Y=0 plane for the R,Z plane
	G4double pos[4], field[6];
	pos[3] = 0.0;
	for(int i=0; i<nR; ++i) {
		pos[0] = 0.0 + i*dR;
		pos[1] = 0.0;
		for(int k=0; k<nZ; ++k) {
			pos[2] = Z0 + k*dZ;
			std::fill_n(field,6,0.0);
			emField->GetFieldValue(pos,field);
			if(!cyl->setField(pos[0],pos[2],field[2],field[0],
					    field[1],field[3],field[5],0))
				return false;
		}
	}

	replaceSpatial(std::move(cyl));
	return true;
}

bool BLFieldMap::writeFile(G4String filename, G4String comment)
{
	if(!impl || !impl->valid(1)) return false;

	// Exclusive creation avoids truncating an existing or concurrently
	// written field map, including a file we could write but not read.
	FILE *f = fopen(filename.c_str(),"wx");
	if(!f) {
		fprintf(stderr,"BLFieldMap: cannot create '%s' (%s)\n",
				filename.c_str(),strerror(errno));
		return false;
	}

	// A multiline comment must never introduce map commands.
	for(char &c : comment) if(c == '\r' || c == '\n') c = ' ';
	fprintf(f,"# %.1000s\n",comment.c_str());
	// Nine full-precision numbers can exceed the input map's line length.
	fprintf(f,"param maxline=%d current=%.17g gradient=%.17g normB=%.17g normE=%.17g\n",
		std::max(maxline,512),current,gradient,normB,normE);

	bool retval = impl->writeFile(f);
	if(time) time->writeFile(f);
	if(ferror(f)) retval = false;
	return fclose(f) == 0 && retval;
}

bool BLFieldMap::createTimeDependence(int n, G4double t[], G4double b[],
					G4double e[], G4double period)
{
	if(time || n < 2 || !t || !b || !std::isfinite(period)) return false;
	for(int i=0; i<n; ++i)
		if(!std::isfinite(t[i]) || !std::isfinite(b[i]) ||
		   (e && !std::isfinite(e[i])) || (i && t[i] <= t[i-1])) return false;
	if(period > 0.0 && (t[0] > 0.0 || t[n-1] < period)) return false;
	time = std::make_unique<TimeImpl>(n,t,b,e);
	if(period > 0.0)
		time->setPeriod(period);
	return true;
}

bool BLFieldMap::getTimeFactor(G4double t, G4double *b, G4double *e)
{
	if(b) *b = (time ? time->factorB(t) : 1.0);
	if(e) *e = (time ? time->factorE(t) : 1.0);
	return true;
}

GridImpl::GridImpl(BLArgumentVector &argv, BLArgumentMap &namedArgs)
							: FieldMapImpl()
{
	nX = 2;
	nY = 2;
	nZ = 2;
	dX = 10.0*mm;
	dY = 10.0*mm;
	dZ = 10.0*mm;
	X0 = 0.0;
	Y0 = 0.0;
	Z0 = 0.0;
	tolerance = 0.01*mm;
	mapBx = 0;
	mapBy = 0;
	mapBz = 0;
	mapEx = 0;
	mapEy = 0;
	mapEz = 0;
	extendX = false;
	extendY = false;
	extendZ = false;
	extendXbits = 0;
	extendYbits = 0;
	extendZbits = 0;
	argInt(nX,"nX",namedArgs);
	argInt(nY,"nY",namedArgs);
	argInt(nZ,"nZ",namedArgs);
	argDouble(dX,"dX",namedArgs);
	argDouble(dY,"dY",namedArgs);
	argDouble(dZ,"dZ",namedArgs);
	argDouble(X0,"X0",namedArgs);
	argDouble(Y0,"Y0",namedArgs);
	argDouble(Z0,"Z0",namedArgs);
	argDouble(tolerance,"tolerance",namedArgs);
}

GridImpl::~GridImpl()
{
	delete[] mapBx;
	delete[] mapBy;
	delete[] mapBz;
	delete[] mapEx;
	delete[] mapEy;
	delete[] mapEz;
}

// A regular mesh must have distinct first and last cells at the
// precision of the coordinates. One plane is legal for output only.
static bool validAxis(double start, double step, int count)
{
	if(!std::isfinite(start) || !std::isfinite(step) || step <= 0.0) return false;
	if(count == 1) return true;
	const double last = start+(count-1)*step;
	return std::isfinite(last) && start+step > start && last > start+(count-2)*step;
}

bool GridImpl::valid(int minPoints) const
{
	return nX >= minPoints && nY >= minPoints && nZ >= minPoints && nX <= INT_MAX/nY/nZ &&
	       validAxis(X0,dX,nX) && validAxis(Y0,dY,nY) && validAxis(Z0,dZ,nZ) &&
	       tolerance >= 0.0 && std::isfinite(tolerance);
}

// Test the physical end face before dividing. Subtraction of a large
// origin can round the quotient at the last point into the previous cell.
// At the adjacent interior value the converse is possible.
static bool cell(double q, double origin, double step, int count,
                 int &index, double &lower)
{
	if(count < 2 || !(q >= origin && q < origin + (count-1)*step)) return false;
	const double t = (q-origin)/step;
	if(!std::isfinite(t)) return false;
	index = int(std::min(t,double(count-2)));
	lower = std::clamp(1.0-(t-index),0.0,1.0);
	return true;
}

void GridImpl::getFieldValue(const G4double local[4], G4double field[6]) 
									const
{
	const bool flipX = extendX && local[0] < 0.0;
	const bool flipY = extendY && local[1] < 0.0;
	const bool flipZ = extendZ && local[2] < 0.0;
	int i,j,k;
	double fx,fy,fz;
	if(!cell(flipX ? -local[0] : local[0],X0,dX,nX,i,fx) ||
	   !cell(flipY ? -local[1] : local[1],Y0,dY,nY,j,fy) ||
	   !cell(flipZ ? -local[2] : local[2],Z0,dZ,nZ,k,fz)) {
		std::fill_n(field,6,0.0);
		return;
	}
	const int bits = (flipX ? extendXbits : 0) ^ (flipY ? extendYbits : 0) ^
	                 (flipZ ? extendZbits : 0);
	double factor[6];
	for(int component=0; component<6; ++component)
		factor[component] = (bits & (1<<component)) ? -1.0 : 1.0;
	const int m = (k*nY+j)*nX+i;

	// now compute the fractional weighting factors for the 8 corners
	const G4double f0 = fx*fy*fz;
	const G4double f1 = (1.0-fx)*fy*fz;
	const G4double f2 = fx*(1.0-fy)*fz;
	const G4double f3 = (1.0-fx)*(1.0-fy)*fz;
	const G4double f4 = fx*fy*(1.0-fz);
	const G4double f5 = (1.0-fx)*fy*(1.0-fz);
	const G4double f6 = fx*(1.0-fy)*(1.0-fz);
	const G4double f7 = (1.0-fx)*(1.0-fy)*(1.0-fz);

	// Finally, compute the components of the field
#define COMPONENT(C)						\
	G4double C = 0.0;					\
	if(map##C) C =	map##C[m]*f0 + map##C[m+1]*f1 + 	\
		map##C[m+nX]*f2 + map##C[m+nX+1]*f3 + 		\
		map##C[m+nY*nX]*f4 + map##C[m+nY*nX+1]*f5 +	\
		map##C[m+nY*nX+nX]*f6 + map##C[m+nY*nX+nX+1]*f7;
	COMPONENT(Bx);
	COMPONENT(By);
	COMPONENT(Bz);
	COMPONENT(Ex);
	COMPONENT(Ey);
	COMPONENT(Ez);

	field[0] = Bx * factor[0];
	field[1] = By * factor[1];
	field[2] = Bz * factor[2];
	field[3] = Ex * factor[3];
	field[4] = Ey * factor[4];
	field[5] = Ez * factor[5];
}

static const char *const gridNames[] = {"Bx","By","Bz","Ex","Ey","Ez"};
static const char *const cylinderNames[] = {"Br","Bz","Bphi","Er","Ez"};

template<size_t N>
static bool extension(const BLArgumentVector &argv, const BLArgumentMap &args,
                      const char *const (&names)[N], double origin, bool &enabled, int &bits)
{
	if(origin < 0.0 || enabled || argv.size() != 1 || args.size() != args.count("flip"))
		return false;
	const auto it = args.find("flip");
	const G4String flip = it == args.end() ? G4String() : it->second;
	if(it != args.end() && (flip.empty() || flip.back() == ',')) return false;
	for(size_t pos=0; pos<flip.size(); ) {
		const auto comma = flip.find(',',pos);
		const auto name = flip.substr(pos,comma-pos);
		const auto match = std::find(std::begin(names),std::end(names),name);
		if(match == std::end(names)) return false;
		bits |= 1 << (match-std::begin(names));
		if(comma == G4String::npos) break;
		pos = comma+1;
	}
	enabled = true;
	return true;
}

template<size_t N>
static void writeExtension(FILE *f, char axis, int bits, const char *const (&names)[N])
{
	fprintf(f,"extend%c",axis);
	const char *sep = " flip=";
	for(size_t i=0; i<N; ++i) {
		if(bits & (1<<i)) {
			fprintf(f,"%s%s",sep,names[i]);
			sep = ",";
		}
	}
	fprintf(f,"\n");
}

bool GridImpl::handleCommand(InputFile &in, BLArgumentVector &argv, 
			BLArgumentMap &namedArgs)
{
	if(argv[0] == "extendX") {
		return extension(argv,namedArgs,gridNames,X0,extendX,extendXbits);
	} else if(argv[0] == "extendY") {
		return extension(argv,namedArgs,gridNames,Y0,extendY,extendYbits);
	} else if(argv[0] == "extendZ") {
		return extension(argv,namedArgs,gridNames,Z0,extendZ,extendZbits);
	} else if(argv[0] == "Bx") {
		return readBlock(in,mapBx,nZ*nY,nX,tesla);
	} else if(argv[0] == "By") {
		return readBlock(in,mapBy,nZ*nY,nX,tesla);
	} else if(argv[0] == "Bz") {
		return readBlock(in,mapBz,nZ*nY,nX,tesla);
	} else if(argv[0] == "Ex") {
		return readBlock(in,mapEx,nZ*nY,nX,megavolt/meter);
	} else if(argv[0] == "Ey") {
		return readBlock(in,mapEy,nZ*nY,nX,megavolt/meter);
	} else if(argv[0] == "Ez") {
		return readBlock(in,mapEz,nZ*nY,nX,megavolt/meter);
	} else if(argv[0] == "data") {
		if(argv.size() != 1 || !namedArgs.empty()) return false;
		while(const char *line = in.getline()) {
			if(isalpha(static_cast<unsigned char>(line[0]))) {
				in.repeatLine();
				break;
			}
			double v[9] = {};
			if(readValues(line,v,9) < 4) return false;
			if(!setField(v[0],v[1],v[2],v[3]*tesla,v[4]*tesla,v[5]*tesla,
			             v[6]*megavolt/meter,v[7]*megavolt/meter,
			             v[8]*megavolt/meter,in.linenumber())) return false;
		}
		return true;
	}
	return false;
}

void GridImpl::getBoundingPoint(int i, G4double point[4])
{
	const double xmax = X0+(nX-1)*dX, ymax = Y0+(nY-1)*dY, zmax = Z0+(nZ-1)*dZ;
	point[0] = (i&1) ? (extendX ? -xmax : X0) : xmax;
	point[1] = (i&2) ? (extendY ? -ymax : Y0) : ymax;
	point[2] = (i&4) ? (extendZ ? -zmax : Z0) : zmax;
	point[3] = 0.0;
}

// Verify the rounded index before conversion to int. In particular, a
// point orders of magnitude outside the map must not wrap into it.
static int gridIndex(double x, double x0, double dx, int count,
                     double tolerance, const char *axis, int line)
{
	const double index = floor((x-x0)/dx+0.5);
	if(index >= 0 && index < count && fabs((x0+index*dx)-x) <= tolerance)
		return int(index);
	BLCommand::printError("BLFieldMap: point off grid, %s=%.17g line=%d",axis,x,line);
	return -1;
}

static void store(float *&component, int size, int index, double value)
{
	if(!component && value != 0.0) component = new float[size]();
	if(component) component[index] = value;
}

bool GridImpl::setField(G4double X, G4double Y, G4double Z, G4double Bx,
	G4double By, G4double Bz, G4double Ex, G4double Ey, G4double Ez,
	int linenumber)
{
	const int i = gridIndex(X,X0,dX,nX,tolerance,"X",linenumber);
	const int j = gridIndex(Y,Y0,dY,nY,tolerance,"Y",linenumber);
	const int k = gridIndex(Z,Z0,dZ,nZ,tolerance,"Z",linenumber);
	if(i<0 || j<0 || k<0) return false;
	if(!fitsComponent(Bx) || !fitsComponent(By) || !fitsComponent(Bz) ||
	   !fitsComponent(Ex) || !fitsComponent(Ey) || !fitsComponent(Ez)) return false;
	const int m = (k*nY+j)*nX+i, count = nX*nY*nZ;
	store(mapBx,count,m,Bx);
	store(mapBy,count,m,By);
	store(mapBz,count,m,Bz);
	store(mapEx,count,m,Ex);
	store(mapEy,count,m,Ey);
	store(mapEz,count,m,Ez);

	return true;
}

bool GridImpl::writeFile(FILE *f)
{
	fprintf(f,"grid X0=%.17g Y0=%.17g Z0=%.17g nX=%d nY=%d nZ=%d "
	        "dX=%.17g dY=%.17g dZ=%.17g tolerance=%.17g\n",
	        X0,Y0,Z0,nX,nY,nZ,dX,dY,dZ,tolerance);
	if(extendX) writeExtension(f,'X',extendXbits,gridNames);
	if(extendY) writeExtension(f,'Y',extendYbits,gridNames);
	if(extendZ) writeExtension(f,'Z',extendZbits,gridNames);
	fprintf(f,"data\n");

	for(int i=0; i<nX; ++i) {
		G4double X = X0 + i*dX;
		for(int j=0; j<nY; ++j) {
			G4double Y = Y0 + j*dY;
			for(int k=0; k<nZ; ++k) {
				G4double Z = Z0 + k*dZ;
				int m = k*nY*nX + j*nX + i;
				BLAssert(m >= 0 && m < nX*nY*nZ);
				G4double Bx = (mapBx ? mapBx[m] : 0.0);
				G4double By = (mapBy ? mapBy[m] : 0.0);
				G4double Bz = (mapBz ? mapBz[m] : 0.0);
				fprintf(f,"%.17g %.17g %.17g %.17g %.17g %.17g",
					X,Y,Z,Bx/tesla,By/tesla,Bz/tesla);
				if(hasE()) {
					G4double Ex = (mapEx ? mapEx[m] : 0.0);
					G4double Ey = (mapEy ? mapEy[m] : 0.0);
					G4double Ez = (mapEz ? mapEz[m] : 0.0);
					fprintf(f," %.17g %.17g %.17g",
						Ex/(megavolt/meter),
						Ey/(megavolt/meter),
						Ez/(megavolt/meter));
				}
				fprintf(f,"\n");
			}
		}
	}
	return true;
}

CylinderImpl::CylinderImpl(BLArgumentVector &argv, BLArgumentMap &namedArgs)
							: FieldMapImpl()
{
	nR = 2;
	nZ = 2;
	dR = 10.0*mm;
	dZ = 10.0*mm;
	Z0 = 0.0;
	tolerance = 0.01*mm;
	mapBz = 0;
	mapBr = 0;
	mapBphi = 0;
	mapEr = 0;
	mapEz = 0;
	extendZ = false;
	extendZbits = 0;
	argInt(nR,"nR",namedArgs);
	argInt(nZ,"nZ",namedArgs);
	argDouble(dR,"dR",namedArgs);
	argDouble(dZ,"dZ",namedArgs);
	argDouble(Z0,"Z0",namedArgs);
	argDouble(tolerance,"tolerance",namedArgs);
}

CylinderImpl::~CylinderImpl()
{
	delete[] mapBr;
	delete[] mapBz;
	delete[] mapBphi;
	delete[] mapEr;
	delete[] mapEz;
}

bool CylinderImpl::valid(int minPoints) const
{
	return nR >= minPoints && nZ >= minPoints && nR <= INT_MAX/nZ &&
	       validAxis(0,dR,nR) && validAxis(Z0,dZ,nZ) &&
	       tolerance >= 0.0 && std::isfinite(tolerance);
}

void CylinderImpl::getFieldValue(const G4double local[4], G4double field[6]) 
									const
{
	const bool extending = extendZ && local[2] < 0;
	const double radius = std::hypot(local[0],local[1]);
	int i,j;
	double fr,fz;
	if(!cell(radius,0.0,dR,nR,i,fr) ||
	   !cell(extending ? -local[2] : local[2],Z0,dZ,nZ,j,fz)) {
		std::fill_n(field,6,0.0);
		return;
	}

	const int m = j*nR+i;
	auto interpolate = [=](const float *map) -> double {
		if(!map) return 0.0;
		return (map[m]*fr + map[m+1]*(1-fr))*fz
		     + (map[m+nR]*fr + map[m+nR+1]*(1-fr))*(1-fz);
	};
	G4double Bz = interpolate(mapBz), Br = interpolate(mapBr);
	G4double Bphi = interpolate(mapBphi);
	G4double Ez = interpolate(mapEz), Er = interpolate(mapEr);
	if(extending) {
		if(extendZbits & 1) Br = -Br;
		if(extendZbits & 2) Bz = -Bz;
		if(extendZbits & 4) Bphi = -Bphi;
		if(extendZbits & 8) Er = -Er;
		if(extendZbits & 16) Ez = -Ez;
	}

	// The meridian at r=0 is chosen to be phi=0, as in createCylinderMap.
	const double c = radius > 0 ? local[0]/radius : 1.0;
	const double s = radius > 0 ? local[1]/radius : 0.0;
	field[0] = Br*c - Bphi*s;
	field[1] = Br*s + Bphi*c;
	field[2] = Bz;
	field[3] = Er*c;
	field[4] = Er*s;
	field[5] = Ez;
}

bool CylinderImpl::handleCommand(InputFile &in, BLArgumentVector &argv, 
			BLArgumentMap &namedArgs)
{
	if(argv[0] == "extendZ") {
		return extension(argv,namedArgs,cylinderNames,Z0,extendZ,extendZbits);
	} else if(argv[0] == "Br") {
		return readBlock(in,mapBr,nZ,nR,tesla);
	} else if(argv[0] == "Bz") {
		return readBlock(in,mapBz,nZ,nR,tesla);
	} else if(argv[0] == "Bphi") {
		return readBlock(in,mapBphi,nZ,nR,tesla);
	} else if(argv[0] == "Er") {
		return readBlock(in,mapEr,nZ,nR,megavolt/meter);
	} else if(argv[0] == "Ez") {
		return readBlock(in,mapEz,nZ,nR,megavolt/meter);
	} else if(argv[0] == "data") {
		if(argv.size() != 1 || namedArgs.size() != namedArgs.count("columns")) return false;
		const bool declared = namedArgs.count("columns") != 0;
		const G4String columns = declared ? namedArgs["columns"] : G4String();
		const bool magnetic = columns == "R,Z,Br,Bz,Bphi";
		const bool full = columns == "R,Z,Br,Bz,Bphi,Er,Ez";
		if(declared && !magnetic && !full) return false;
		bool legacy = false, extended = false;
		while(const char *line = in.getline()) {
			if(isalpha(static_cast<unsigned char>(line[0]))) {
				in.repeatLine();
				break;
			}
			double v[7] = {};
			const int n = readValues(line,v,7);
			if(n < 3 || (magnetic && n != 5) || (full && n != 7)) return false;
			// In the original format a fifth column is Er, never Bphi.
			const bool phi = magnetic || n == 7;
			if(n >= 5) {
				if(phi) extended = true;
				else legacy = true;
				if(legacy && extended) return false;
			}
			const int electric = phi ? 5 : 4;
			if(!setField(v[0],v[1],v[3]*tesla,v[2]*tesla,
			             phi ? v[4]*tesla : 0.0,
			             v[electric]*megavolt/meter,v[electric+1]*megavolt/meter,
			             in.linenumber())) return false;
		}
		return true;
	}
	return false;
}

void CylinderImpl::getBoundingPoint(int i, G4double point[4])
{
	point[0] = (i&1 ? 1.0 : -1.0) * (nR-1) * dR;
	point[1] = (i&2 ? 1.0 : -1.0) * (nR-1) * dR;
	if(extendZ)
		point[2] = (i&4 ? 1.0 : -1.0) * fabs(Z0+(nZ-1)*dZ);
	else
		point[2] = (i&4 ? Z0 : Z0+(nZ-1)*dZ);
	point[3] = 0.0;
}

bool CylinderImpl::setField(G4double R, G4double Z, G4double Bz, G4double Br,
		G4double Bphi, G4double Er, G4double Ez, int linenumber)
{
	const int i = gridIndex(R,0.0,dR,nR,tolerance,"R",linenumber);
	const int j = gridIndex(Z,Z0,dZ,nZ,tolerance,"Z",linenumber);
	if(i<0 || j<0) return false;
	if(!fitsComponent(Br) || !fitsComponent(Bphi) || !fitsComponent(Bz) ||
	   !fitsComponent(Er) || !fitsComponent(Ez)) return false;
	const int m = j*nR+i, count = nR*nZ;
	store(mapBr,count,m,Br);
	store(mapBz,count,m,Bz);
	store(mapBphi,count,m,Bphi);
	store(mapEr,count,m,Er);
	store(mapEz,count,m,Ez);

	return true;
}

bool CylinderImpl::writeFile(FILE *f)
{
	fprintf(f,"cylinder Z0=%.17g nR=%d nZ=%d dR=%.17g dZ=%.17g tolerance=%.17g\n",
	        Z0,nR,nZ,dR,dZ,tolerance);
	if(extendZ) writeExtension(f,'Z',extendZbits,cylinderNames);
	if(mapBphi) {
		// 3.08 ignores column names and would read Bphi as Er.
		// Stop that reader before the first row with the extended layout.
		fprintf(f,"# Requires a Bphi-aware reader. Units are mm, T and MV/m.\n");
		fprintf(f,"require Bphi\n");
		fprintf(f,"data columns=R,Z,Br,Bz,Bphi,Er,Ez\n");
	} else {
		fprintf(f,"data\n");
	}

	for(int i=0; i<nR; ++i) {
		G4double R = i*dR;
		for(int j=0; j<nZ; ++j) {
			G4double Z = Z0 + j*dZ;
			int m = j*nR + i;
			BLAssert(m >= 0 && m < nR*nZ);
			G4double Br = (mapBr ? mapBr[m] : 0.0);
			G4double Bz = (mapBz ? mapBz[m] : 0.0);
			fprintf(f,"%.17g %.17g %.17g %.17g",R,Z,Br/tesla,Bz/tesla);
			if(mapBphi) fprintf(f," %.17g",mapBphi[m]/tesla);
			if(mapBphi || hasE()) {
				G4double Er = (mapEr ? mapEr[m] : 0.0);
				G4double Ez = (mapEz ? mapEz[m] : 0.0);
				fprintf(f," %.17g %.17g", Er/(megavolt/meter),
						    Ez/(megavolt/meter));
			}
			fprintf(f,"\n");
		}
	}
	return true;
}


