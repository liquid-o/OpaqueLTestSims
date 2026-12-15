#include <Opaqueltestsims.hh>

namespace OPAQUELTESTSIMS {
Opaqueltestsims::Opaqueltestsims(RAT::AnyParse *p, int argc, char **argv)
    : Rat(p, argc, argv) {
  // Append an additional data directory (for ratdb and geo)
  char *opaqueltestsimsdata = getenv("OPAQUELTESTSIMSDATA");
  if (opaqueltestsimsdata != NULL) {
    ratdb_directories.insert(static_cast<std::string>(opaqueltestsimsdata) +
                             "/ratdb");
    model_directories.insert(static_cast<std::string>(opaqueltestsimsdata) +
                             "/models");
  }
  
  this->Configure();
  
  RAT::ProcBlockManager::AppendProcessor<LiquidONtupleProc>();
  // Initialize a geometry factory
  // Include a new type of processor
  // Add a unique component to the datastructure
}
} // namespace OPAQUELTESTSIMS
