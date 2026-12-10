#pragma once
#include "Garfield/Medium.hh"
namespace Garfield { struct MediumConductor : Medium { bool IsConductor() const override { return true; } }; }
