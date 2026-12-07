#include <RAT/AnyParse.hh>
#include <RAT/Rat.hh>
#include <Opaqueltestsims.hh>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
  auto parser = new RAT::AnyParse(argc, argv);
  auto opaqueltestsims = OPAQUELTESTSIMS::Opaqueltestsims(parser, argc, argv);
  opaqueltestsims.Begin();
  opaqueltestsims.Report();
}
