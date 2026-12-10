#pragma once
#include <string>
#include "Garfield/Medium.hh"
namespace Garfield { struct MediumMagboltz : Medium { bool LoadGasFile(const std::string&) { return true; } }; }
