#include "evo/phenotypes/cell_1d.hh"
#include "evo/parameters.hh"

void Cell1DPhenotype::init(const Parameters &_params) {
  this->fitness = -1.0;
}

void Cell1DPhenotype::from_genotype(const LinearGenome &genotype, const Parameters &params, rng::RNG &rng) {
  this->grn.from_genome(genotype);

  this->mrna_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->mrna_states_dt = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->protein_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(genotype.n_genes)
  );
  this->signal_states = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(params.n_signal_gene_types)
  );
  this->transls = cells_concentrations(
    params.n_dev_cells,
    std::vector<double>(params.n_gene_types)
  );
}

void Cell1DPhenotype::determine_fitness(const Parameters &params) {
  this->fitness = 2;
}
