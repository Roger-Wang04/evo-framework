#pragma once

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/petal1d.hh"
#include "evo/phenotypes/noop.hh"

// Genotype and phenotype to use
using Genotype = LinearGenome;
using Phenotype = Petal1DPhenotype;
// using Phenotype = NoopPhenotype<Genotype>;
