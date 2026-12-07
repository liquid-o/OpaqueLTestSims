#ifndef __LIQUIDO_NtupleProc__
#define __LIQUIDO_NtupleProc__

#include <Config.hh>
#include <RAT/DS/EV.hh>
#include <RAT/DS/Root.hh>
#include <RAT/OutNtupleProc.hh>
#include <RAT/Processor.hh>
#include <string>

class TBranch;

namespace OPAQUELTESTSIMS {

  class LiquidONtupleProc : public RAT::OutNtupleProc {
  public:
    
    LiquidONtupleProc();
    ~LiquidONtupleProc();

    void AssignAdditionalAddresses() override;
    void AssignAdditionalMetaAddresses() override;
    void FillEvent(RAT::DS::Root*, RAT::DS::EV*) override;
    void FillNoTriggerEvent(RAT::DS::Root*) override;
    void FillMeta() override;

    void SetI(std::string param, int value) override;

    struct LiquidONtupleOptions {
      bool tracking;
      bool tracking_addVolumes;
      bool tracking_PruneSteps;
    };
    LiquidONtupleOptions liquidOoptions;

  protected:

    std::map<std::string, int> volumeCodeMap; // NICO
    std::vector<int> volumeCodeIndex; // NICO
    std::vector<std::string> volumeName; // NICO
    std::vector<std::vector<int>> trackVolume; // NICO
    
    // Track identifiers
    std::vector<int> trackID;
    std::vector<int> trackParentID;
    
    // Direction vectors
    std::vector<std::vector<double>> trackDirX;
    std::vector<std::vector<double>> trackDirY;
    std::vector<std::vector<double>> trackDirZ;
    
    // Track polarization
    std::vector<std::vector<double>> trackPolX;
    std::vector<std::vector<double>> trackPolY;
    std::vector<std::vector<double>> trackPolZ;

    TBranch *volbranch = nullptr;

  };

}  // namespace OPAQUELTESTSIMS
#endif
