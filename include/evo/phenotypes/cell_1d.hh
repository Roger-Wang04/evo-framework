#include "evo/genotypes/grn.hh"
#include "evo/gpm.hh"

class Cell1DPhenotype : public gpm::Phenotype<LinearGenome> {
public:
  typedef std::vector<std::vector<double>> cells_concentrations;

  GRN grn;

  void init(const Parameters &params);
  void from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng);
  void determine_fitness(const Parameters &params);

private:
  cells_concentrations mrna_states;
  cells_concentrations mrna_states_dt;
  cells_concentrations protein_states;
  cells_concentrations signal_states;

  // Sums of mRNA concentrations used for translation in protein integration
  cells_concentrations transls;

  void develop(const Parameters &params);
};
