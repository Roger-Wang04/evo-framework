#include "evo/phenotypes/petal.hh"

#include <gtest/gtest.h>

#include <thirdparty/Xoshiro256PlusPlusSIMD.hh>

#include "evo/math.hh"
#include "test_utils.hh"

TEST(PetalPhenotype, ActivatingAndInhibitingExpressions) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Create sample genome
  std::vector<Gene> chromosome = {
      Gene(0, 25.0, 25.0, {TFBS(0, 1.0, 5.0)}),
      Gene(3, 25.0, 25.0, {TFBS(0, 1.0, 5.0)}),
      Gene(11, 25.0, 25.0,
           {
               TFBS(3, 1.0, 5.0),
           }),
      Gene(10, 25.0, 25.0, {TFBS(3, -1.0, 5.0), TFBS(11, -1.0, 5.0)}),
  };
  LinearGenome genome(chromosome);

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  petal.determine_fitness(params, RNG);

  // Genes which should have non-zero protein concentrations as they have an
  // activating path from the morphogen
  std::set<std::size_t> activated_gene_types = {
      0, 3, 11,
      params.constitutive_gene_type  //  Housekeeping gene is also expected to have
                                     //  non-zero protein concentration
  };

  for (const auto g : activated_gene_types) {
    double protein_sum =
        std::reduce(petal.protein_states[g].begin(), petal.protein_states[g].end());
    EXPECT_NE(protein_sum, 0.0);
  }

  // Genes which should have zero protein concentrations
  std::set<std::size_t> nonactivated_gene_types = {1, 2, 4, 5, 6, 7, 8, 9, 10};

  for (const auto g : nonactivated_gene_types) {
    double protein_sum =
        std::reduce(petal.protein_states[g].begin(), petal.protein_states[g].end());
    EXPECT_EQ(protein_sum, 0.0);
  }
}

TEST(PetalPhenotype, DiffusionMassBalance) {  // Check This
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Create genome with only gene 0 (diffusing morphogen)
  std::vector<Gene> chromosome = {Gene(0, 25.0, 25.0, {})};
  LinearGenome genome(chromosome);

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  // Diffusion requirements
  PetalPhenotype::Solver solver;
  solver.analyzePattern(petal.morphology.diffusion_laplacians[0]);
  solver.factorize(petal.morphology.diffusion_laplacians[0]);

  Eigen::MatrixXd b(params.n_dev_cells, 1);

  // First get some morphogen transcription and translation
  for (std::size_t t = 0; t < 100; t++) {
    petal.intracellular_dynamics(params);
  }

  double morphogen_total_conc = 0.0;

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    morphogen_total_conc +=
        petal.protein_states[0][n] * petal.morphology.cells[n].area;
  }

  // Diffuse the morphogen
  for (std::size_t t = 0; t < 100; t++) {
    petal.diffusion(params, b, solver);
    double conc_after_diffusion = 0.0;
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      conc_after_diffusion +=
          petal.protein_states[0][n] * petal.morphology.cells[n].area;
    }

    double delta = std::abs(conc_after_diffusion - morphogen_total_conc);

    // Ensure the total mass stays equal throughout diffusion
    EXPECT_LT(delta, 1e-9);
  }
}

TEST(PetalPhenotype, SimpleGeneRegulationTimeseries) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  params.protein_decay = 0.2;
  params.dt = 0.2;

  // Create simple genome: gene 10 activates gene 9 (gene 10 receives signal)
  std::vector<Gene> chromosome = {Gene(9, 80.0, 0.9, {TFBS(10, 1.0, 100.0)}),
                                  Gene(10, 80.0, 0.9, {})};
  LinearGenome genome(chromosome);

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  constexpr double INIT_MRNA_9 = 0.0;
  constexpr double INIT_MRNA_10 = 100.0;

  // Set initial states for genes 9 and 10 in all cells
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    petal.mrna_states[0][n] = INIT_MRNA_9;
    petal.mrna_states[1][n] = INIT_MRNA_10;
  }

  std::vector<std::vector<double>> mrnas_gene_9 = {};
  std::vector<std::vector<double>> proteins_gene_9 = {};
  std::vector<std::vector<double>> mrnas_gene_10 = {};
  std::vector<std::vector<double>> proteins_gene_10 = {};

  constexpr std::size_t TIME = 100;

  // Do transcription and translation
  for (std::size_t t = 0; t < TIME; t++) {
    mrnas_gene_9.push_back(std::vector<double>());
    proteins_gene_9.push_back(std::vector<double>());
    mrnas_gene_10.push_back(std::vector<double>());
    proteins_gene_10.push_back(std::vector<double>());

    // Save mRNA and protein values at each time point to compare to expected
    // values
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      mrnas_gene_9.back().push_back(petal.mrna_states[0][n]);
      proteins_gene_9.back().push_back(petal.protein_states[9][n]);
      mrnas_gene_10.back().push_back(petal.mrna_states[1][n]);
      proteins_gene_10.back().push_back(petal.protein_states[10][n]);
    }

    petal.intracellular_dynamics(params);
  }

  // Pre-computed timeseries of mRNAs and proteins calculated in Python
  const std::vector<double> expected_mrnas_gene_9 = {0.0,
                                                     0.003660140686657644,
                                                     0.07259463242278388,
                                                     0.3153641026524019,
                                                     0.781941858179395,
                                                     1.4458172937695992,
                                                     2.2415355463828046,
                                                     3.0976593958740555,
                                                     3.952821503156447,
                                                     4.7604991747691425,
                                                     5.488552905691815,
                                                     6.116926259264188,
                                                     6.6350326691359784,
                                                     7.039403965869524,
                                                     7.331756469580472,
                                                     7.51746593044056,
                                                     7.604389283942552,
                                                     7.601963010392351,
                                                     7.520515975628957,
                                                     7.370746938172663,
                                                     7.163328746706848,
                                                     6.908611063695887,
                                                     6.6164009690983026,
                                                     6.29580625290807,
                                                     5.955129987075295,
                                                     5.601807485088014,
                                                     5.24237838008496,
                                                     4.882487586357087,
                                                     4.526909592584468,
                                                     4.179591040283263,
                                                     3.843706981317844,
                                                     3.5217266493419457,
                                                     3.2154850503005608,
                                                     2.9262571798429726,
                                                     2.654832198476088,
                                                     2.4015854190918597,
                                                     2.166546465415494,
                                                     1.949462425796591,
                                                     1.7498552410857722,
                                                     1.5670729198911049,
                                                     1.4003344661166495,
                                                     1.2487686333973558,
                                                     1.1114467930744845,
                                                     0.9874103230070669,
                                                     0.8756930012169741,
                                                     0.7753389288925903,
                                                     0.6854165191704088,
                                                     0.6050290782958412,
                                                     0.5333224803090717,
                                                     0.4694904004405591,
                                                     0.4127775301176417,
                                                     0.3624811511722294,
                                                     0.3179514009974618,
                                                     0.27859051584233485,
                                                     0.24385129740374945,
                                                     0.2132350091645125,
                                                     0.18628887396659477,
                                                     0.1626033132656135,
                                                     0.14180904135381664,
                                                     0.12357410439800139,
                                                     0.10760093416097674,
                                                     0.09362346945421743,
                                                     0.08140438437527878,
                                                     0.07073245088251376,
                                                     0.061420053927870984,
                                                     0.05330086990146545,
                                                     0.04622771325932803,
                                                     0.04007055165590314,
                                                     0.03471468646150251,
                                                     0.030059093015921523,
                                                     0.026014913183112588,
                                                     0.02250409158297825,
                                                     0.019458146161973763,
                                                     0.01681706342106796,
                                                     0.014528308561896455,
                                                     0.012545940968996236,
                                                     0.010829825760213727,
                                                     0.00934493256221627,
                                                     0.00806071316637657,
                                                     0.006950550262862915,
                                                     0.005991270014798123,
                                                     0.0051627118024599895,
                                                     0.00444734902668222,
                                                     0.003829955401420086,
                                                     0.0032973116812542885,
                                                     0.002837948256057232,
                                                     0.0024419194995402363,
                                                     0.0021006061797030095,
                                                     0.0018065426271169718,
                                                     0.001553265712059164,
                                                     0.0013351830048954092,
                                                     0.001147457787296375,
                                                     0.0009859088466149216,
                                                     0.0008469232239602937,
                                                     0.0007273803001431414,
                                                     0.000624585794709471,
                                                     0.000536214423667161,
                                                     0.00046026011310074783,
                                                     0.000394992800441557,
                                                     0.0003389209743773523};
  const std::vector<double> expected_proteins_gene_9 = {0.0,
                                                        0.0,
                                                        0.002159143419594664,
                                                        0.02866280769805476,
                                                        0.12223282704825897,
                                                        0.32554599404534823,
                                                        0.6680977969619948,
                                                        1.163165886092704,
                                                        1.8098154584791508,
                                                        2.5964389474912624,
                                                        3.504264998675321,
                                                        4.510300575891435,
                                                        5.589609531147749,
                                                        6.716992309372021,
                                                        7.868175289911548,
                                                        9.020616843943975,
                                                        10.154021122683488,
                                                        11.250632128544694,
                                                        12.295364162408388,
                                                        13.275811452125629,
                                                        14.182169563545633,
                                                        15.007093570809843,
                                                        15.745512336606426,
                                                        16.394414099545777,
                                                        16.95261545537052,
                                                        17.42052342336857,
                                                        17.79989837271825,
                                                        18.0936239854836,
                                                        18.305489053247285,
                                                        18.439984686374466,
                                                        18.50211943175735,
                                                        18.497253837625315,
                                                        18.430955172508273,
                                                        18.30887230206804,
                                                        18.136630153090557,
                                                        17.91974274572895,
                                                        17.66354344624678,
                                                        17.37313087246026,
                                                        17.05332875947616,
                                                        16.708658049211184,
                                                        16.343319488105934,
                                                        15.9611850884152,
                                                        15.565796915637582,
                                                        15.160371795847192,
                                                        14.74781068159068,
                                                        14.330711565230631,
                                                        13.911384977625579,
                                                        13.49187125300247,
                                                        13.073958874435439,
                                                        12.659203336363548,
                                                        12.248946069921915,
                                                        11.844333073159133,
                                                        11.446332971678222,
                                                        11.055754306484033,
                                                        10.673261905731195,
                                                        10.299392246685606,
                                                        9.93456775465408,
                                                        9.579110018026153,
                                                        9.23325192399889,
                                                        8.897148739043992,
                                                        8.570888172667004,
                                                        8.25449947334727,
                                                        7.947961612483945,
                                                        7.6512106163622535,
                                                        7.364146108158144,
                                                        7.086637122298273,
                                                        6.818527252488566,
                                                        6.55963919275351,
                                                        6.3097787281651225,
                                                        6.068738228808333,
                                                        5.8362996971074494,
                                                        5.612237415067339,
                                                        5.396320234372656,
                                                        5.188313548721938,
                                                        4.987980984312353,
                                                        4.795085841079199,
                                                        4.609392314161818,
                                                        4.430666522132892,
                                                        4.25867736580094,
                                                        4.093197238879109,
                                                        3.9340026095049385,
                                                        3.780874489489657,
                                                        3.6335988062631026,
                                                        3.4919666907510862,
                                                        3.355774692864367,
                                                        3.2248249348801608,
                                                        3.0989252117459642,
                                                        2.977889046219174,
                                                        2.8615357057626847,
                                                        2.749690187235004,
                                                        2.642183174632694,
                                                        2.538850974453105,
                                                        2.4395354326371073,
                                                        2.3440838365162158,
                                                        2.2523488047183338,
                                                        2.164188167574104,
                                                        2.079464840205041,
                                                        1.998046690159392,
                                                        1.919806401186706,
                                                        1.8446213345026528};

  const std::vector<double> expected_mrnas_gene_10 = {100.0,
                                                      83.62,
                                                      69.923044,
                                                      58.4696493928,
                                                      48.89232082225936,
                                                      40.883758671573275,
                                                      34.186999001169575,
                                                      28.587168564777997,
                                                      23.90459035386736,
                                                      19.989018453903885,
                                                      16.714817231154427,
                                                      13.976930168691332,
                                                      11.687509007059692,
                                                      9.773095031703313,
                                                      8.17226206551031,
                                                      6.833645539179721,
                                                      5.714294399862083,
                                                      4.778292977164673,
                                                      3.9956085875050995,
                                                      3.341127900871764,
                                                      2.793851150708969,
                                                      2.33621833222284,
                                                      1.9535457694047387,
                                                      1.6335549723762424,
                                                      1.3659786679010137,
                                                      1.1422313620988276,
                                                      0.9551338649870396,
                                                      0.7986829379021625,
                                                      0.6678586726737883,
                                                      0.5584634220898217,
                                                      0.4669871135515089,
                                                      0.39049462435177174,
                                                      0.3265316048829515,
                                                      0.27304572800312404,
                                                      0.2283208377562123,
                                                      0.19092188453174475,
                                                      0.15964887984544496,
                                                      0.13349839332676106,
                                                      0.11163135649983759,
                                                      0.0933461403051642,
                                                      0.0780560425231783,
                                                      0.06527046275788169,
                                                      0.054579160958140666,
                                                      0.04563909439319722,
                                                      0.03816341073159152,
                                                      0.031912244053756825,
                                                      0.026685018477751458,
                                                      0.02231401245109577,
                                                      0.01865897721160628,
                                                      0.015602636744345172,
                                                      0.013046924845621432,
                                                      0.010909838555908642,
                                                      0.009122807000450806,
                                                      0.007628491213776964,
                                                      0.006378944352960297,
                                                      0.0053340732679454,
                                                      0.004460352066655944,
                                                      0.0037297463981377003,
                                                      0.003118813938122745,
                                                      0.0026079522150582396,
                                                      0.0021807696422317,
                                                      0.0018235595748341475,
                                                      0.001524860516476314,
                                                      0.0012750883638774939,
                                                      0.0010662288898743604,
                                                      0.0008915805977129402,
                                                      0.0007455396958075606,
                                                      0.0006234202936342821,
                                                      0.0005213040495369867,
                                                      0.00043591444622282825,
                                                      0.000364511659931529,
                                                      0.00030480465003474456,
                                                      0.0002548776483590534,
                                                      0.00021312868955784044,
                                                      0.00017821821020826617,
                                                      0.00014902606737615215,
                                                      0.00012461559753993844,
                                                      0.00010420356266289652,
                                                      8.713501909871406e-05,
                                                      7.28623029703447e-05,
                                                      6.0927457743802235e-05,
                                                      5.094754016536743e-05,
                                                      4.260233308628025e-05,
                                                      3.5624070926747544e-05,
                                                      2.9788848108946296e-05,
                                                      2.490943478870089e-05,
                                                      2.0829269370311684e-05,
                                                      1.741743504745463e-05,
                                                      1.4564459186681563e-05,
                                                      1.2178800771903123e-05,
                                                      1.0183913205465392e-05,
                                                      8.51578822241016e-06,
                                                      7.120902111579376e-06,
                                                      5.954498345702674e-06,
                                                      4.979151516676576e-06,
                                                      4.163566498244952e-06,
                                                      3.481574305832429e-06,
                                                      2.911292434537077e-06,
                                                      2.434422733759904e-06,
                                                      2.0356642899700317e-06};
  const std::vector<double> expected_proteins_gene_10 = {0.0,
                                                         17.8,
                                                         31.9866,
                                                         43.179027112,
                                                         51.894006841128004,
                                                         58.562594879317956,
                                                         63.54425020358873,
                                                         67.13860141781623,
                                                         69.59528424676832,
                                                         71.12216618728338,
                                                         71.89222255753677,
                                                         72.04928490042681,
                                                         71.71284650235714,
                                                         70.98207952272136,
                                                         69.93919292107388,
                                                         68.65223920622861,
                                                         67.17746033531844,
                                                         65.56124829334941,
                                                         63.84178351018542,
                                                         62.05040392516206,
                                                         60.21274885765088,
                                                         58.34971460725716,
                                                         56.478252657788346,
                                                         54.61203630055709,
                                                         52.76201726265822,
                                                         50.9368903888484,
                                                         49.14348146805913,
                                                         47.387070822478904,
                                                         45.67166320918432,
                                                         44.000212855120225,
                                                         42.3748110003315,
                                                         40.79684211533067,
                                                         39.267113947544324,
                                                         37.78596570646975,
                                                         36.35335799036069,
                                                         34.96894746625916,
                                                         33.63214882102845,
                                                         32.342186087856625,
                                                         31.09813510722481,
                                                         29.898958592478568,
                                                         28.743535028627726,
                                                         27.630682431074643,
                                                         26.55917782214742,
                                                         25.52777314216979,
                                                         24.535208193798724,
                                                         23.580221119712036,
                                                         22.661556831260892,
                                                         21.777973736764505,
                                                         20.92824906049963,
                                                         20.11118299527171,
                                                         19.325601891197554,
                                                         18.57036064968513,
                                                         17.844344463480425,
                                                         17.146470020158073,
                                                         16.47568626680393,
                                                         15.830974817240042,
                                                         15.211350069445928,
                                                         14.615859089391511,
                                                         14.043581307946233,
                                                         13.493628069555728,
                                                         12.965142064723423,
                                                         12.457296672782583,
                                                         11.969295236813826,
                                                         11.500370288702657,
                                                         11.049782739114283,
                                                         10.616821044483402,
                                                         10.200800360886046,
                                                         9.801061692805167,
                                                         9.41697104325947,
                                                         9.047918570484518,
                                                         8.693317755292952,
                                                         8.352604582360936,
                                                         8.025236737960093,
                                                         7.710692826053465,
                                                         7.40847160417891,
                                                         7.118091240136514,
                                                         6.839088590163156,
                                                         6.571018499005122,
                                                         6.3134531220782755,
                                                         6.0659812697262065,
                                                         5.828207773442868,
                                                         5.5997528738113855,
                                                         5.380251629820129,
                                                         5.169353349146469,
                                                         4.966721038944552,
                                                         4.772030876632889,
                                                         4.584971700148272,
                                                         4.405244517112408,
                                                         4.23256203234504,
                                                         4.06664819315085,
                                                         3.907237751805874,
                                                         3.7540758446716342,
                                                         3.60691758737081,
                                                         3.46552768546645,
                                                         3.329680060096871,
                                                         3.1991574880300435,
                                                         3.0737512556141025,
                                                         2.953260826114256,
                                                         2.8374935199406304,
                                                         2.726264207286204};

  for (std::size_t t = 0; t < TIME; t++) {
    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      const double mrna_9_delta =
          std::abs(expected_mrnas_gene_9[t] - mrnas_gene_9[t][n]);
      EXPECT_LT(mrna_9_delta, 1e-12);

      const double protein_9_delta =
          std::abs(expected_proteins_gene_9[t] - proteins_gene_9[t][n]);
      EXPECT_LT(protein_9_delta, 1e-12);

      const double mrna_10_delta =
          std::abs(expected_mrnas_gene_10[t] - mrnas_gene_10[t][n]);
      EXPECT_LT(mrna_10_delta, 1e-12);

      const double protein_10_delta =
          std::abs(expected_proteins_gene_10[t] - proteins_gene_10[t][n]);
      EXPECT_LT(protein_10_delta, 1e-12);
    }
  }
}

TEST(PetalPhenotype, DimerWithZeroMonomer) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  // Ensure the housekeeping gene isn't one of our test genes
  params.housekeeping_gene_type = 0;

  params.dimer_gene_ids = {7};
  params.dimer_reactions = {{9, 10, 7}};  // 9 + 10 <-> 7

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;
  //
  // Create genome with only dimer gene
  Gene dimer_gene = Gene(7, params);
  dimer_gene.ks = {0.01, 0.001};
  LinearGenome genome({dimer_gene});

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  // Set initial concentration of one of the monomers only
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    petal.protein_states[9][n] = 500.0;
  }

  // Then develop
  petal.determine_fitness(params, RNG);

  // As the other monomer's and the dimer's concentrations were zero, they should
  // still be zero
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    EXPECT_EQ(petal.protein_states[10][n], 0.0);
    EXPECT_EQ(petal.protein_states[7][n], 0.0);

    // The present monomer should still be non-zero though
    EXPECT_NE(petal.protein_states[9][n], 0.0);
  }
}

TEST(PetalPhenotype, DimerNonZeroDimers) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  // Ensure the housekeeping gene isn't one of our test genes
  params.housekeeping_gene_type = 0;

  params.dimer_gene_ids = {7};
  params.dimer_reactions = {{9, 10, 7}};  // 9 + 10 <-> 7

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Create genome with only dimer gene
  Gene dimer_gene = Gene(7, params);
  dimer_gene.ks = {0.01, 0.001};
  LinearGenome genome({dimer_gene});

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  // Set initial monomer concentrations
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    petal.protein_states[9][n] = 800.0;
    petal.protein_states[10][n] = 800.0;
  }

  petal.determine_fitness(params, RNG);

  // Ensure that monomers and dimers have non-zero concentrations
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    EXPECT_NE(petal.protein_states[9][n], 0.0);
    EXPECT_NE(petal.protein_states[10][n], 0.0);
    EXPECT_NE(petal.protein_states[7][n], 0.0);
  }
}

TEST(PetalPhenotype, HousekeepingAndConstitutiveGene) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  params.use_housekeeping_gene = true;

  constexpr std::size_t HOUSEKEEPING_ID = 11;
  params.housekeeping_gene_type = HOUSEKEEPING_ID;

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Fewer steps so we can measure the housekeeping proteins
  params.n_dev_steps = 100;

  // Create genome with housekeeping gene and no gene interactions
  LinearGenome genome({Gene(2, params), Gene(5, params), Gene(9, params),
                       Gene(10, params), Gene(HOUSEKEEPING_ID, params)});

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  petal.determine_fitness(params, RNG);

  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    for (std::size_t gene_id = 0; gene_id < params.n_gene_types; gene_id++) {
      // Housekeeping protein should be the only one to have concentrations
      if (gene_id == HOUSEKEEPING_ID) {
        EXPECT_NE(petal.protein_states[gene_id][n], 0.0);
      } else {
        EXPECT_EQ(petal.protein_states[gene_id][n], 0.0);
      }
    }
  }
}

TEST(PetalPhenotype, TFBSGeneIdMapping) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  constexpr std::size_t HOUSEKEEPING_ID = 11;
  params.housekeeping_gene_type = HOUSEKEEPING_ID;

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_signal_gene_types = 3;
  params.n_dev_cells = 320;

  // Create genome with housekeeping gene and no gene interactions
  LinearGenome genome({
      Gene(2, 80.0, 0.9,
           {
               TFBS(3, 1.0, 100.0),
               TFBS(4, 1.0, 100.0),
               TFBS(5, 1.0, 100.0),
               TFBS(2, 1.0, 100.0),
               TFBS(9, 1.0, 100.0),
               TFBS(10, 1.0, 100.0),
           }),
      Gene(3, params),  // signal gene
      Gene(4, params),  // signal gene
      Gene(2, 80.0, 0.9,
           {// signal gene
            TFBS(3, 1.0, 100.0), TFBS(4, 1.0, 100.0)}),
      Gene(9, params),  // immobile gene
      Gene(10, params)  // immobile gene
  });

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);

  EXPECT_EQ(petal.tfbs_types.size(), 8);

  // TFBS with signalling gene with id 3 should map to n_gene_types + 3 -
  // n_diff_gene_types
  EXPECT_EQ(petal.tfbs_types[0], params.n_gene_types + 3 - params.n_diff_gene_types);
  // TFBS with signalling gene with id 4 should map to n_gene_types + 4 -
  // n_diff_gene_types
  EXPECT_EQ(petal.tfbs_types[1], params.n_gene_types + 4 - params.n_diff_gene_types);
  // TFBS with signalling gene with id 5 should map to n_gene_types + 4 -
  // n_diff_gene_types
  EXPECT_EQ(petal.tfbs_types[2], params.n_gene_types + 5 - params.n_diff_gene_types);
  // TFBS with diffusing gene with id 2 should map to 2
  EXPECT_EQ(petal.tfbs_types[3], 2);
  // TFBS with immobile gene with id 9 should map to 9
  EXPECT_EQ(petal.tfbs_types[4], 9);
  // TFBS with immobile gene with id 10 should map to 10
  EXPECT_EQ(petal.tfbs_types[5], 10);
  // TFBS with signalling gene with id 3 should map to n_gene_types + 3 -
  // n_diff_gene_types
  EXPECT_EQ(petal.tfbs_types[6], params.n_gene_types + 3 - params.n_diff_gene_types);
  // TFBS with signalling gene with id 4 should map to n_gene_types + 4 -
  // n_diff_gene_types
  EXPECT_EQ(petal.tfbs_types[7], params.n_gene_types + 4 - params.n_diff_gene_types);
}

TEST(PetalPhenotype, WienerProcessRNGs) {
  rng::Xoshiro256PlusPlus simd_rng;

  constexpr double EXPECTED_MEAN = 0.0;
  constexpr double EXPECTED_STDEV = 1.0;
  const rng::Xoshiro256PlusPlus::simd_double_type EXPECTED_STDEV_VEC = 1.0;

  constexpr std::size_t N_RANDOMS = 2 << 24;  // 2^24

  double mean_sum = 0.0;
  double mean2_sum = 0.0;

  for (std::size_t n = 0; n < N_RANDOMS / 8; n++) {
    auto rands1 = simd_rng.next_doubles_simd();
    auto rands2 = simd_rng.next_doubles_simd();

    math::generate_wiener_random(rands1, rands2, EXPECTED_STDEV_VEC);

    mean_sum += rands1[0] + rands1[1] + rands1[2] + rands1[3] + rands2[0] +
                rands2[1] + rands2[2] + rands2[3];
    mean2_sum += rands1[0] * rands1[0] + rands1[1] * rands1[1] +
                 rands1[2] * rands1[2] + rands1[3] * rands1[3] +
                 rands2[0] * rands2[0] + rands2[1] * rands2[1] +
                 rands2[2] * rands2[2] + rands2[3] * rands2[3];
  }

  double mean = mean_sum / (double)N_RANDOMS;
  double stdev = std::sqrt(mean2_sum / ((double)N_RANDOMS - 1) - mean * mean);

  double delta_mean = std::abs(mean - EXPECTED_MEAN);
  double delta_stdev = std::abs(stdev - EXPECTED_STDEV);

  ASSERT_LT(delta_mean, 5e-4);
  ASSERT_LT(delta_stdev, 5e-4);
}

// TODO Implement the test for pigment formation
/*
Test whether the pigment concentration is conserved during development.
*/
#ifdef USE_PIGMENT

#ifdef USE_STOCHASTIC_DIFF
void print_histogram(const double *data, size_t n, int bins) {
  double min = data[0], max = data[0];
  for (size_t i = 1; i < n; ++i) {
    if (data[i] < min) min = data[i];
    if (data[i] > max) max = data[i];
  }

  double bin_width = (max - min) / bins;
  int *counts = (int *)calloc(bins, sizeof(int));

  for (size_t i = 0; i < n; ++i) {
    int bin = (int)((data[i] - min) / bin_width);
    if (bin == bins) bin = bins - 1;  // edge case
    counts[bin]++;
  }

  int max_count = 0;
  for (int i = 0; i < bins; ++i)
    if (counts[i] > max_count) max_count = counts[i];

  for (int i = 0; i < bins; ++i) {
    double bin_start = min + i * bin_width;
    printf("[%6.2f - %6.2f] | ", bin_start, bin_start + bin_width);
    int bar_len = (int)(50.0 * counts[i] / max_count);  // scale to 50 chars
    for (int j = 0; j < bar_len; ++j) printf("#");
    printf(" (%d)\n", counts[i]);
  }

  free(counts);
}
TEST(PetalPhenotype, RNG_WienerNoiseDistributions) {
  void print_histogram(const double *data, size_t n,
                       int bins);  // Make sure this is defined above

  rng::RNG RNG = rng::init_seeded_rng(42);

  Parameters params;
  disable_dimers(params);
  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_dev_steps = 700;
  params.n_morphologies = 1;
  params.n_gene_types = 2;
  params.n_dev_cells = 320;

  LinearGenome genome({
      Gene(0, params),
      Gene(1, params),
  });

  PetalPhenotype::pre_run(params);

  std::vector<double> acc_mrna, acc_protein, acc_antho, acc_flavo;

  for (int i = 0; i < 100; ++i) {
    PetalPhenotype petal(genome, params, RNG);
    petal.generate_intracellular_random_numbers(params, RNG);

    for (const auto &v : petal.Ws_mrna)
      acc_mrna.insert(acc_mrna.end(), v.begin(), v.end());

    for (const auto &v : petal.Ws_protein)
      acc_protein.insert(acc_protein.end(), v.begin(), v.end());

    acc_antho.insert(acc_antho.end(), petal.Ws_antho.begin(), petal.Ws_antho.end());
    acc_flavo.insert(acc_flavo.end(), petal.Ws_flavo.begin(), petal.Ws_flavo.end());
  }

  auto stats_and_plot = [](const std::string &label,
                           const std::vector<double> &data) {
    std::cout << "\n--- " << label << " (accumulated over 100 runs) ---\n";
    print_histogram(data.data(), data.size(), 50);

    double sum = 0.0, sq_sum = 0.0;
    for (double x : data) {
      sum += x;
      sq_sum += x * x;
    }
    double mean = sum / data.size();
    double stddev = std::sqrt(sq_sum / data.size() - mean * mean);
    std::cout << "Mean: " << mean << ", Stddev: " << stddev << "\n";
  };

  stats_and_plot("Ws_mrna", acc_mrna);
  stats_and_plot("Ws_protein", acc_protein);
  stats_and_plot("Ws_antho", acc_antho);
  stats_and_plot("Ws_flavo", acc_flavo);
}
constexpr static std::size_t PRIG_GENE_TYPE = 7;
constexpr static std::size_t DIG_GENE_TYPE = 8;
TEST(PetalPhenotype, PigmentConcervationMass_STOCH) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_dev_steps = 700;
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Fewer steps so we can measure the housekeeping proteins
  // params.n_dev_steps = 100;

  // Create genome with housekeeping gene and no gene interactions
  LinearGenome genome({
      Gene(PRIG_GENE_TYPE, params),
      Gene(DIG_GENE_TYPE, params),
  });

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);
  constexpr double INIT_MRNA = 60.0;
  constexpr double INIT_PROTEIN = 600.0;
  constexpr double INIT_SUBSTRATE = 600.0;
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    petal.protein_states[PRIG_GENE_TYPE][n] = INIT_PROTEIN;
    petal.protein_states[DIG_GENE_TYPE][n] = INIT_PROTEIN;
    petal.substrate[n] = INIT_SUBSTRATE;
  }

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    petal.intracellular_dynamics_stoch(params, RNG);

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      // Ensure the substrate is conserved
      petal.protein_states[PRIG_GENE_TYPE][n] = INIT_PROTEIN;
      petal.protein_states[DIG_GENE_TYPE][n] = INIT_PROTEIN;
      EXPECT_LE(std::abs(petal.substrate[n] + petal.antho_pigments[n] +
                         petal.flavo_pigments[n] - INIT_SUBSTRATE),
                1e-12);
      EXPECT_GE(petal.antho_pigments[n], 0.0);
      EXPECT_GE(petal.flavo_pigments[n], 0.0);
      EXPECT_GE(petal.substrate[n], 0.0);
      EXPECT_GE(petal.antho_ES[n], 0.0);
      EXPECT_GE(petal.flavo_ES[n], 0.0);

      EXPECT_LE(petal.protein_states[7][n] - petal.protein_states[8][n], 1e-12);
      // EXPECT_LE(petal.antho_ES[n] - petal.flavo_ES[n], 1e-12);
    }
  }
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    // Ensure the substrate is conserved

    // EXPECT_LE(std::abs(petal.antho_pigments[n] - petal.flavo_pigments[n]), 1e-12);
    EXPECT_LE(petal.substrate[n], 1e-12);
  }
}
#else
TEST(PetalPhenotype, PigmentConcervationMass_DETER) {
  rng::RNG RNG = rng::init_seeded_rng(11);

  Parameters params;
  disable_dimers(params);

  // params.use_housekeeping_gene = true;

  // constexpr std::size_t HOUSEKEEPING_ID = 11;
  // params.housekeeping_gene_type = HOUSEKEEPING_ID;

  params.morphology_database = PROJECT_SOURCE_DIR "/tests/data";
  params.n_dev_steps = 1400;
  params.n_morphologies = 1;
  params.n_gene_types = 12;
  params.n_dev_cells = 320;

  // Fewer steps so we can measure the housekeeping proteins
  // params.n_dev_steps = 100;

  // Create genome with housekeeping gene and no gene interactions
  LinearGenome genome({
      Gene(8, params),
      Gene(7, params),
  });

  PetalPhenotype::pre_run(params);

  PetalPhenotype petal(genome, params, RNG);
  constexpr double INIT_MRNA = 600.0;
  constexpr double INIT_SUBSTRATE = 600.0;
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    petal.mrna_states[1][n] = INIT_MRNA;
    petal.mrna_states[0][n] = INIT_MRNA;
    petal.substrate[n] = INIT_SUBSTRATE;
  }

  for (std::size_t i = 0; i < params.n_dev_steps; i++) {
    petal.intracellular_dynamics(params);

    for (std::size_t n = 0; n < params.n_dev_cells; n++) {
      // Ensure the substrate is conserved
      petal.mrna_states[1][n] = INIT_MRNA;
      petal.mrna_states[0][n] = INIT_MRNA;
      EXPECT_LE(std::abs(petal.substrate[n] + petal.antho_pigments[n] +
                         petal.flavo_pigments[n] - INIT_SUBSTRATE),
                1e-10);
      EXPECT_GE(petal.antho_pigments[n], 0.0);
      EXPECT_GE(petal.flavo_pigments[n], 0.0);
      EXPECT_GE(petal.substrate[n], 0.0);
      EXPECT_GE(petal.antho_ES[n], 0.0);
      EXPECT_GE(petal.flavo_ES[n], 0.0);

      EXPECT_LE(petal.protein_states[7][n] - petal.protein_states[8][n], 1e-12)
          << "antho_E" << petal.protein_states[7][n] << " flavo_E"
          << petal.protein_states[8][n];
      EXPECT_LE(petal.antho_ES[n] - petal.flavo_ES[n], 1e-12);
    }
  }
  for (std::size_t n = 0; n < params.n_dev_cells; n++) {
    // Ensure the substrate is conserved

    EXPECT_LE(std::abs(petal.antho_pigments[n] - petal.flavo_pigments[n]), 1e-12);
    EXPECT_LE(petal.substrate[n], 1e-12);
  }
}
#endif  // USE_STOCHASTIC_DIFF
#endif
