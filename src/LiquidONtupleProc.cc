#include <LiquidONtupleProc.hh>
#include <RAT/DB.hh>
#include <RAT/DBLink.hh>
#include <RAT/DS/EV.hh>
#include <RAT/DS/Root.hh>
#include <RAT/DS/RunStore.hh>
#include <RAT/Log.hh>
#include <RAT/Processor.hh>
#include <RAT/Rat.hh>

namespace OPAQUELTESTSIMS {

  LiquidONtupleProc::LiquidONtupleProc() : RAT::OutNtupleProc() {
    // The registered this->name is used by the macro when calling
    // /rat/proc liquidontuple
    this->name = "liquidontuple";
    
    // defaultFilename = "output.liquidontuple.root";
    liquidOoptions.tracking = false;
    liquidOoptions.tracking_addVolumes = false; // NICO
    liquidOoptions.tracking_PruneSteps = false; // NICO

  }

  LiquidONtupleProc::~LiquidONtupleProc() {
  }

  void LiquidONtupleProc::AssignAdditionalAddresses() {
    if (liquidOoptions.tracking && !options.tracking) {
      // Save particle tracking information
      this->outputTree->Branch("trackPDG", &trackPDG);
      
      // Track identifiers - G4 & parent/daughter
      this->outputTree->Branch("trackID", &trackID);
      this->outputTree->Branch("trackParentID", &trackParentID);
      
      // Track positions
      this->outputTree->Branch("trackPosX", &trackPosX);
      this->outputTree->Branch("trackPosY", &trackPosY);
      this->outputTree->Branch("trackPosZ", &trackPosZ);
      
      // Track momenta
      this->outputTree->Branch("trackMomX", &trackMomX);
      this->outputTree->Branch("trackMomY", &trackMomY);
      this->outputTree->Branch("trackMomZ", &trackMomZ);
      
      // Track directions 
      this->outputTree->Branch("trackDirX", &trackDirX);
      this->outputTree->Branch("trackDirY", &trackDirY);
      this->outputTree->Branch("trackDirZ", &trackDirZ);
      
      // Track polarization
      this->outputTree->Branch("trackPolX", &trackPolX);
      this->outputTree->Branch("trackPolY", &trackPolY);
      this->outputTree->Branch("trackPolZ", &trackPolZ);
      
      // Track energies - Kinetic energy, deposited energy, Quenched deposited energy
      this->outputTree->Branch("trackKE", &trackKE);
      this->outputTree->Branch("trackDep", &trackDep);
      this->outputTree->Branch("trackQDep", &trackQDep);
      
      // Track Time
      this->outputTree->Branch("trackTime", &trackTime);
      
      // Track physics & simulation manager processes
      this->outputTree->Branch("trackProcess", &trackProcess);
      
      // Volume tracking and information
      if(liquidOoptions.tracking_addVolumes) { // NICO
        this->outputTree->Branch("trackVolume", &trackVolume); // NICO
      } // NICO
    }
  }

  void LiquidONtupleProc::AssignAdditionalMetaAddresses() {
    if (liquidOoptions.tracking && !options.tracking) {
      this->metaTree->Branch("processCodeMap", &processCodeMap);
      if(liquidOoptions.tracking_addVolumes) { // NICO
        this->volbranch = this->metaTree->Branch("volumeCodeMap", &volumeCodeMap); // NICO
      } // NICO
    }
  }

  void LiquidONtupleProc::FillMeta() {
    
    if(liquidOoptions.tracking_addVolumes) { // NICO
      this->volbranch->Fill();
      // Do not fill again when TTree->Fill() is called in the parent desctuctor
      this->volbranch->SetStatus(0);
    }

  }

  void LiquidONtupleProc::FillEvent(RAT::DS::Root* ds, RAT::DS::EV* ev) {

    RAT::DS::EV *ev0 = ds->GetEV(0);
    int ev0id = ev0->GetID();
    int evid = ev->GetID();

    if(ev0id == evid) {
      this->FillNoTriggerEvent(ds);
    }

  }

  void LiquidONtupleProc::FillNoTriggerEvent(RAT::DS::Root* ds) {

    // Tracking copied from RAT::NTupleProc
    // Addition to add volumes / prune steps
    if (liquidOoptions.tracking && !options.tracking) {

      RAT::DS::MC *mc = ds->GetMC();

      int nTracks = mc->GetMCTrackCount();
      // Clear previous event
      trackPDG.clear();
      trackID.clear();
      trackParentID.clear();
      trackPosX.clear();
      trackPosY.clear();
      trackPosZ.clear();
      trackMomX.clear();
      trackMomY.clear();
      trackMomZ.clear();
      trackDirX.clear();
      trackDirY.clear();
      trackDirZ.clear();
      trackPolX.clear();
      trackPolY.clear();
      trackPolZ.clear();
      trackKE.clear();
      trackDep.clear();
      trackQDep.clear();
      trackTime.clear();
      trackProcess.clear();
      trackVolume.clear();

      std::vector<double> xtrack, ytrack, ztrack;
      std::vector<double> pxtrack, pytrack, pztrack;
      std::vector<double> dxtrack, dytrack, dztrack;
      std::vector<double> polXtrack, polYtrack, polZtrack;
      std::vector<double> kinetic, globaltime;
      std::vector<double> deposited, quenchedDeposited;
      std::vector<int> processMapID;
      std::vector<int> volumeMapID; // NICO
      for (int trk = 0; trk < nTracks; trk++) {
        RAT::DS::MCTrack *track = mc->GetMCTrack(trk);
        // NICO
        if(liquidOoptions.tracking_PruneSteps) { // NICO
          track->PruneIntermediateMCTrackSteps(); // NICO
        } // NICO
        trackPDG.push_back(track->GetPDGCode());
        trackID.push_back(track->GetID());
        trackParentID.push_back(track->GetParentID());
        xtrack.clear();
        ytrack.clear();
        ztrack.clear();
        pxtrack.clear();
        pytrack.clear();
        pztrack.clear();
        dxtrack.clear();
        dytrack.clear();
        dztrack.clear();
        polXtrack.clear();
        polYtrack.clear();
        polZtrack.clear();
        kinetic.clear();
        deposited.clear();
        quenchedDeposited.clear();
        globaltime.clear();
        processMapID.clear();
        volumeMapID.clear();
        int nSteps = track->GetMCTrackStepCount();
        for (int stp = 0; stp < nSteps; stp++) {
          RAT::DS::MCTrackStep *step = track->GetMCTrackStep(stp);
          // Process
          std::string proc = step->GetProcess();
          if (processCodeMap.find(proc) == processCodeMap.end()) {
            processCodeMap[proc] = processCodeMap.size();
            processCodeIndex.push_back(processCodeMap.size() - 1);
            processName.push_back(proc);
          }
          processMapID.push_back(processCodeMap[proc]);
          // Volume
          if(liquidOoptions.tracking_addVolumes) { // NICO
            std::string vol = step->GetVolume(); // NICO
            if (volumeCodeMap.find(vol) == volumeCodeMap.end()) { // NICO
              volumeCodeMap[vol] = volumeCodeMap.size(); // NICO
              volumeCodeIndex.push_back(volumeCodeMap.size() - 1); // NICO
              volumeName.push_back(vol); // NICO
            } // NICO
            volumeMapID.push_back(volumeCodeMap[vol]); // NICO
            //RAT::info << dformat("vol %s %d %d %d\n", vol.c_str(), volumeCodeMap.size(), volumeCodeMap[vol], volumeMapID.back());
          }
          TVector3 tv = step->GetEndpoint();
          TVector3 momentum = step->GetMomentum();
          TVector3 polarization = step->GetPolarization();
          kinetic.push_back(step->GetKE());
          globaltime.push_back(step->GetGlobalTime());
          xtrack.push_back(tv.X());
          ytrack.push_back(tv.Y());
          ztrack.push_back(tv.Z());
          pxtrack.push_back(momentum.X());
          pytrack.push_back(momentum.Y());
          pztrack.push_back(momentum.Z());
          TVector3 direction = momentum.Unit();
          dxtrack.push_back(direction.X());
          dytrack.push_back(direction.Y());
          dztrack.push_back(direction.Z());
          polXtrack.push_back(polarization.X());
          polYtrack.push_back(polarization.Y());
          polZtrack.push_back(polarization.Z());
          deposited.push_back(step->GetDepositedEnergy());
          quenchedDeposited.push_back(step->GetQuenchedDepositedEnergy());
        }
        trackKE.push_back(kinetic);
        trackTime.push_back(globaltime);
        trackPosX.push_back(xtrack);
        trackPosY.push_back(ytrack);
        trackPosZ.push_back(ztrack);
        trackMomX.push_back(pxtrack);
        trackMomY.push_back(pytrack);
        trackMomZ.push_back(pztrack);
        trackDirX.push_back(dxtrack);
        trackDirY.push_back(dytrack);
        trackDirZ.push_back(dztrack);
        trackPolX.push_back(polXtrack);
        trackPolY.push_back(polYtrack);
        trackPolZ.push_back(polZtrack);
        trackDep.push_back(deposited);
        trackQDep.push_back(quenchedDeposited);
        trackProcess.push_back(processMapID);
        trackVolume.push_back(volumeMapID);
      }
    }

  }

  void LiquidONtupleProc::SetI(std::string param, int value) {

    if (param == "include_tracking") {
      options.tracking = value ? true : false;
    }
    if (param == "include_mcparticles") {
      options.mcparticles = value ? true : false;
    }
    if (param == "include_pmthits") {
      options.pmthits = value ? true : false;
    }
    if (param == "include_untriggered_events") {
      options.untriggered = value ? true : false;
    }
    if (param == "include_mchits") {
      options.mchits = value ? true : false;
    }
    if (param == "include_liquidotracking") {
      liquidOoptions.tracking = value ? true : false;
    }
    if (param == "include_volumes_liquidotrack") { // NICO
      liquidOoptions.tracking_addVolumes = value ? true : false; // NICO
    } // NICO
    if (param == "prune_liquidotrack") { // NICO
      liquidOoptions.tracking_PruneSteps = value ? true : false; // NICO
    } // NICO

    if (options.tracking) {

      if (liquidOoptions.tracking) {
        //throw ParamInvalid(param,
        RAT::warn << dformat(
          "\nWARNING::LIQUIDONTUPLE::include_liquidotracking\nDo not use \"include_liquidotracking\" with \"include_tracking\". Use one or the other.\n"
          "Use \"include_tracking\" for a standard ratpac tracking.\n"
          "Use \"include_liquidotracking\" just if interested in using \"include_volumes_liquidotrack\" and/or \"prune_liquidotrack\".\n"
          "\"include_volumes_liquidotrack\" -> add a map for volume name and ID + the volume ID of where each step happened\n"
          "\"prune_liquidotrack\" -> save just the first and last steps of the track, pruning all the centrals\n"
          "Setting \"include_liquidotracking\" OFF\n");

        liquidOoptions.tracking = false;

      }
      if (!liquidOoptions.tracking && liquidOoptions.tracking_addVolumes) {
        //throw ParamInvalid(param,
        RAT::warn << dformat(
          "\nWARNING::LIQUIDONTUPLE::include_volumes_liquidotrack\nTo use \"include_volumes_liquidotrack\" the flag \"include_liquidotracking\" should be ON (and \"include_tracking\" OFF).\n"
          "Setting \"include_volumes_liquidotrack\" OFF\n");

        liquidOoptions.tracking_addVolumes = false;

      }
      if (!liquidOoptions.tracking && liquidOoptions.tracking_PruneSteps) {
        //throw ParamInvalid(param,
        RAT::warn << dformat(
          "\nWARNING::LIQUIDONTUPLE::prune_liquidotrack\nTo use \"prune_liquidotrack\" the flag \"include_liquidotracking\" should be ON (and \"include_tracking\" OFF).\n"
          "Setting \"prune_liquidotrack\" OFF\n\n");

        liquidOoptions.tracking_PruneSteps = false;

      }
    }

  }

}  // namespace OPAQUELTESTSIMS
