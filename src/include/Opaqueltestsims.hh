#ifndef __OPAQUELTESTSIMS_Opaqueltestsims__
#define __OPAQUELTESTSIMS_Opaqueltestsims__

#include <Config.hh>
#include <RAT/AnyParse.hh>
#include <RAT/ProcAllocator.hh>
#include <RAT/ProcBlockManager.hh>
#include <RAT/Rat.hh>
#include <LiquidONtupleProc.hh>

namespace OPAQUELTESTSIMS {
class Opaqueltestsims : public RAT::Rat {
public:
  Opaqueltestsims(RAT::AnyParse *p, int argc, char **argv);
};
} // namespace OPAQUELTESTSIMS

#endif // __OPAQUELTESTSIMS_Opaqueltestsims__
