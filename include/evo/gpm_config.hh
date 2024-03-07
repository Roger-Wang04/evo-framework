#pragma once

#include "evo/genotypes/linear_genome.hh"
#include "evo/phenotypes/petal/petal.hh"
#include "evo/phenotypes/noop.hh"

// Genotype and phenotype to use
using Genotype = LinearGenome;
using Phenotype = PetalPhenotype;
// using Phenotype = NoopPhenotype<Genotype>;
