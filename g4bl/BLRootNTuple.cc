// Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
//	RootNTuple.cc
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

#ifdef G4BL_ROOT

#include <stdio.h>
#include <memory>
#include <vector>
#include <time.h>

#include "BLAssert.hh"
#include "BLNTuple.hh"
#include "BLParam.hh"
#include "BLTrackFile.hh"
#include "BLFOR009.hh"
#include "BLCommand.hh"

#include "TROOT.h"
#include "TPluginManager.h"

#include "TFile.h"
#include "TNtuple.h"
#include "TDirectory.h"


/**	class RootNTuple implements a Root NTuple.
 **/
class RootNTuple : public BLNTuple {
	G4String name;
	Long64_t nEntries;
	G4String title;
	TNtuple *ntuple;
	std::vector<float> values;
	std::unique_ptr<TFile> readFile;
	Long64_t readIndex;
	static TFile *file;
	static G4String filename;
	friend class RootNTupleHandler;
public:
	RootNTuple(G4String category, G4String name, G4String fields);
	RootNTuple(TFile *file, TNtuple *nt, G4String fields);
	// Each file owns its TNtuples. Closing a file deletes them.
	~RootNTuple() override = default;
	virtual void appendRow(double data[], int n);
	virtual bool readRow(double data[], int ndata);
	void flush();
	void close();
	void doSummary();
};
TFile *RootNTuple::file=0;
G4String RootNTuple::filename;

class RootNTupleHandler : public BLNTupleHandler {
	static void init() {
	    static bool firstCall=true;
	    if(firstCall) {
		/* magic line from Rene - for future reference! */
		gROOT->GetPluginManager()->AddHandler("TVirtualStreamerInfo",
			"*",
			"TStreamerInfo",
			"RIO",
			"TStreamerInfo()");
		firstCall = false;
	    }
	}
public:
	RootNTupleHandler() {
		// cannot init() here -- gROOT not setup
		BLNTuple::registerHandler("root",this); 
		BLNTuple::registerHandler("Root",this); 
	}
	BLNTuple *create(G4String type, G4String category,
			G4String name, G4String fields, G4String filename) {
		init();
		return new RootNTuple(category,name,fields);
	}
	BLNTuple *read(G4String type, G4String category, G4String name,
					G4String fields, G4String filename);
	void closeFiles() override;
};
RootNTupleHandler defaultRootNTupleHandler;


RootNTuple::RootNTuple(G4String category, G4String _name, G4String fields)
			: BLNTuple(_name,fields)
{
	name = _name;
	nEntries = 0;
	title = "";
	ntuple = 0;
	readIndex = 0;

	if(file == 0) {
		filename = Param.getString("histoFile");
		if(filename == "") return;
		if(filename.find(".root") == filename.npos)
			filename.append(".root");
		file = new TFile(filename.c_str(),"recreate");
		if(file->IsZombie()) {
			G4Exception("RootNTuple","Cannot create file",
				FatalException,filename);
		}
	}
	if(file->IsZombie()) {
		return;
	}

	// create the directory(s) for category, and cd() to it
	TDirectory *dir = file;
	if(!dir->cd()) {
		G4Exception("RootNTuple","Cannot cd into file",
				FatalException,filename);
	}
	for(G4String::size_type place=0,next=0; next!=category.npos; place=next+1) {
		next = category.find("/",place);
		G4String tmp = category.substr(place,next-place);
		if(tmp.size() == 0) continue;
		TDirectory *d = dir->GetDirectory(tmp);
		if(!d) d = dir->mkdir(tmp,tmp);
		if(!d || !d->cd()) {
			G4Exception("RootNTuple","Cannot create directory",
				FatalException,tmp);
		}
		dir = d;
	}
	
	title = name;
	if(category.size() != 0) {
		title = category;
		title += "/";
		title += name;
	}
	// created in current directory of the Root file:
	ntuple = new TNtuple(name,title,fields);
	if(!ntuple) return;

	nData = ntuple->GetNvar();
}

void RootNTuple::appendRow(double data[], int n)
{
	if(!file || !ntuple || readFile) {
		G4Exception("RootNTuple","NTuple not open for writing",FatalException,title);
		return;
	}
	BLAssert(n==nData && n>0);

	values.assign(data,data+n);
	if(ntuple->Fill(values.data()) < 0 || file->TestBit(TFile::kWriteError)) {
		G4Exception("RootNTuple","Cannot fill NTuple",FatalException,title);
		return;
	}

	++nEntries;
	doCallbacks(data,n);
}

BLNTuple *RootNTupleHandler::read(G4String type, G4String category,
			G4String name, G4String fields, G4String filename)
{
	init();

	auto readFile = std::make_unique<TFile>(filename.c_str(),"read");
	if(readFile->IsZombie()) {
		G4Exception("RootNTuple","Cannot read file",
				JustWarning,filename);
		return 0;
	}

	if(category != "") name = category+"/"+name;
	TNtuple *ntuple = nullptr;
	readFile->GetObject(name.c_str(),ntuple);
	if(!ntuple) {
		name = filename + ":" + name;
		G4Exception("RootNTuple","Cannot find NTuple",
				JustWarning,name);
		return 0;
	}

	return new RootNTuple(readFile.release(),ntuple,fields);
}

RootNTuple::RootNTuple(TFile *file, TNtuple *nt, G4String fields)
					: BLNTuple(nt->GetName(),fields)
{
	ntuple = nt;
	name = ntuple->GetName();
	nData = ntuple->GetNvar();
	nEntries = ntuple->GetEntries();
	title = ntuple->GetTitle();
	readFile.reset(file);
	readIndex = 0;
	values.resize(nData);
	// A missing field must not shift all subsequent variables one slot.
	// A beam may omit the *trailing* triplet PolX, PolY, PolZ.
	int ifield = 0;
	bool missing = false;
	for(const auto &field : BLCommand::splitString(fields,":")) {
		if(field.empty()) continue;
		if(!ntuple->GetBranch(field.c_str())) {
			missing = true;
			continue;
		}
		if(missing || ifield >= nData ||
		   ntuple->SetBranchAddress(field.c_str(),&values[ifield]) < 0) {
			// Only a contiguous prefix is usable. The caller checks
			// whether its format permits the missing trailing fields.
			ifield = 0;
			break;
		}
		++ifield;
	}
	nData = ifield;
}

bool RootNTuple::readRow(double data[], int ndata)
{
	BLAssert(ntuple!=0 && ndata==nData);
	if(readIndex >= nEntries) return false;
	if(ntuple->GetEntry(readIndex) <= 0) {
		char message[512];
		snprintf(message,sizeof(message),"%.370s, entry %lld",
				name.c_str(),static_cast<long long>(readIndex));
		G4Exception("RootNTuple","Cannot read NTuple entry",FatalException,message);
		return false;
	}
	++readIndex;
	for(int i=0; i<ndata; ++i)
		data[i] = values[i];
	return true;
}

void RootNTuple::flush()
{
	if(!file || readFile || !ntuple) return;
	if(ntuple->AutoSave("SaveSelf,Overwrite") < 0 || file->TestBit(TFile::kWriteError))
		G4Exception("RootNTuple","Cannot save NTuple",FatalException,title);
}

void RootNTuple::close()
{
	if(!ntuple) return;
	if(readFile) {
		ntuple = nullptr;
		readFile.reset();
		return;
	}
	// trace can close an individual tree at the end of every track.
	// Save and release that tree, leaving the shared file open.
	TDirectory::TContext context(ntuple->GetDirectory());
	if(ntuple->Write("",TObject::kOverwrite) <= 0)
		file->SetBit(TFile::kWriteError);
	ntuple->SetDirectory(nullptr);
	delete ntuple;
	ntuple = nullptr;
}

void RootNTupleHandler::closeFiles()
{
	if(!RootNTuple::file) return;
	// Clear the shared pointer before any error can re-enter closeAll().
	std::unique_ptr<TFile> output(RootNTuple::file);
	RootNTuple::file = nullptr;
	const bool failed = output->TestBit(TFile::kWriteError);
	output->Close();
	if(failed || output->TestBit(TFile::kWriteError)) {
		G4Exception("RootNTuple","Cannot write ROOT file",FatalException,RootNTuple::filename);
		return;
	}
	printf("NTuple wrote Root File '%s'\n",RootNTuple::filename.c_str());
}

void RootNTuple::doSummary()
{
	printf("NTuple %-15s %8lld entries\n",name.c_str(),static_cast<long long>(nEntries));
}

#else
int noRoot = 0;
#endif // G4BL_ROOT
