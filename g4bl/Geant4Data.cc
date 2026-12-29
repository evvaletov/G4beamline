// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	Geant4Data.cc

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>

#include "Geant4Data.hh"
#include "Util.hh"

#ifdef __APPLE__
#define BIN "MacOS"
#else
#define BIN "bin"
#endif

// baseURL ends with '/'
// download URL is baseURL+defs[i].name+".tar.gz"
std::string Geant4Data::baseURL = "https://cern.ch/geant4-data/datasets/";

static const Geant4Data defs[] = {
#include "Geant4Datasets.hh"
};

bool Geant4Data::setup(bool overwriteEnv)
{
	std::vector<Geant4Data> data = list();
	if(data.size() == 0) return false;
	std::string dir = directory();

	bool retval = true;
	for(std::vector<Geant4Data>::iterator i=data.begin(); i!=data.end(); ++i) {
		// check if environment variable already set
		if(overwriteEnv || getenv(i->env.c_str()) == 0) {
			// check if dir exists
			std::string d = dir + "/" + i->dir;
			struct stat info;
			if(stat(d.c_str(),&info) == 0) {
				const char *n = i->env.c_str();
				const char *v = d.c_str();
#ifndef WIN32
				setenv(n,v,1);
#else
				_putenv_s(n,v);
#endif
			} else if(i->required) {
				retval = false;
				fprintf(stderr,"Geant4Data: required dataset "
					"%s not found\n",i->name.c_str());
			}
		}
	}
	return retval;
}

std::string Geant4Data::directory(bool check)
{
	std::string retval("");
	std::string g4bl_dir(getG4blDir()); // exits program if not found
	struct stat info;

	// First, look for the file .data in g4bl_dir. If present
	// it contains the path to the Geant4Data directory.
	std::string dotData = g4bl_dir + "/.data";
	FILE *f = fopen(dotData.c_str(),"r");
	if(f != 0) {
		char line[1024];
		if(fgets(line,sizeof(line),f)) {
			   retval = line;
			   std::string::size_type p=retval.find_first_of("\r\n");
			   if(p != retval.npos) retval.erase(p,retval.npos);
		}
		fclose(f);
		if(check && stat(retval.c_str(),&info) != 0) 
			retval = "";
	}
	if(retval != "") return retval;

	// Prefer the data directory exported by the selected Geant4.
	const char *data = getenv("GEANT4_DATA_DIR");
	if(data && *data && (!check || stat(data,&info) == 0)) return data;

	// Fall back to Geant4Data in HOME
	if(getenv("HOME") != 0) {
		retval = getenv("HOME");
		retval += "/Geant4Data";
		if(check && stat(retval.c_str(),&info) != 0) 
			retval = "";
	}

#ifdef WIN32
	// Third, if not in HOME, use C:\Geant4Data
	if(retval == "" || (retval != "" && stat(retval.c_str(),&info) != 0))  {
		retval = "C:\\Geant4Data";
		if(check && stat(retval.c_str(),&info) != 0) 
			retval = "";
	}
#endif // WIN32

	return retval;
}

std::vector<Geant4Data> Geant4Data::list()
{
	std::vector<Geant4Data> retval;

	for(const Geant4Data *p=defs; p->env!=""; ++p)
		retval.push_back(*p);

	return retval;
}

void Geant4Data::printEnv()
{
	for(const Geant4Data *p=defs; p->env!=""; ++p) {
		const char *name = p->env.c_str();
		const char *value = getenv(name);
		if(value)
			printf("%s=%s\n",name,value);
	}
}

void Geant4Data::runG4bldata()
{
	std::string g4bl_dir(getG4blDir()); // exits program if not found
	std::string path = "\"" + g4bl_dir + "/" BIN "/g4bldata" + "\"";
	printf("Running %s\n",path.c_str());
	system(path.c_str());
	printf("%s returns\n",path.c_str());
	// now that the data are probably there, try to find them again
	setup(false);
}

