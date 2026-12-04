/*
 * biomaterialWorld.h
 *
 * File Contents: Contains declarations for the BMWorld class.
 *
 * Author: Yvonna
 * Contributors: Caroline Shung
 *               Nuttiiya Seekhao
 *               Kimberley Trickey
 */

#ifndef BMWORLD_H
#define BMWORLD_H

#include "../../Agent/Usr_Agents/Cell.h"
#include "../../Agent/biology_parameters_config.h"
#include "../../ArrayChain/ArrayChain.h"
#include "../../Chemistry/chemical_environment.h"
#include "../../ECM/ECM.h"
#include "../../common.h"
#include "../World.h"

#include <map>
#include <memory>
#include <new>
#include <stdlib.h>
#include <vector>

class Cell;
class Stem;
class Progen;
class NP;
class Collagen;
class Aggrecan;
class Hyaluronan;
class ECM;

using namespace std;

/*
 BMWORLD (BIOMATERIAL WORLD) CLASS DESCRIPTION: BMWorld is a derived class of
 the parent class World.
 *                                                The BMWorld class manages the
 model world.
 *                                                It is used to initialize
 cells, ECM, patches, and chemicals; to destroy
 *                                                agent ArrayChains; to execute
 each timestep of the model; to sprout agents;
 *                                                to count patches; and to
 output data.
 */
class BMWorld : public World {
public:
  /*
   * Description:	BMWorld constructor.
   *
   * Return: void
   *
   * Parameters: width    -- Width (x dimension) of the world in millimeters
   *             length   -- Length (y dimension) of the world in millimeters
   *             height   -- Height (z dimension) of the world in millimeters
   *             plength  -- Length of each patch (grid point) in millimeters
   */
  BMWorld(double width = 5,     // mm
          double length = 4,    // mm
          double height = 3,    // mm
          double plength = 0.01 // mm (10 um)
  );

  /*
   * Description:	BMWorld destructor.
   *
   * Return: void
   * Parameters: void
   * NOTE: Function is called implicitly: chonds.~ArrayChain()
   */
  ~BMWorld();

  /*
   * Description:	Destructor function for the Cell ArrayChain
   *
   * Return: void
   *
   * Parameters: &agent  -- Reference to cell that will be destroyed
   */
  void destroyCell(Cell *&agent);

  /*
   * Description:	Assign a patch type to each patch within bounds of type
   *
   * Return: void
   * Parameters: void
   */
  void assignPatches(int type, int xmin, int xmax, int ymin, int ymax, int zmin,
                     int zmax);

  /*
   * Description:	Assign a patch type to each patch in the world in row
   * major index manner
   *
   * Return: void
   * Parameters: void
   */
  void initializePatches();

  /** Copy baseline_total_mass from simulation_config.json (chemistry section)
   * into baselineChem.
   */
  void sync_baseline_chem_from_config();

  /** Set baseline p* on patches via ChemicalEnvironment (after facade is
   * wired). */
  void initializeChemBaseline();

  /*
   * Description:	Initializes all cells to their correct patches
   *
   * Return: void
   * Parameters: void
   */
  void initializeCells();

  /*
   * Description:	Initializes collagen, aggrecan and hyaluronan to their
   * correct patches
   *
   * Return: void
   * Parameters: void
   */
  void initializeECM();

  /*
   * Description:	Initializes all damaged patches. Sprouts platelets and
   * fragments ECM on the damaged patches.
   *
   * Return: void
   * Parameters: void
   */
  void initializeDamage();

  /*
   * Description:	Each call to go() simulates 30 minutes or 'real-world'
   * time of the biological model.
   *
   * Return: 0 on success
   * Parameters: void
   */
  int go();

  /*
   * Description:	Entry function for sprouting cells
   *              Selects the appropriate sprouting function to apply
   *
   * Return: void
   *
   * Parameters: num          -- Number of cells to sprout
   *             patchType    -- Type of patches of sprout on
   *             agentType    -- Type of agent to sprout
   *
   *             Physical boundaries of the sprouting area/volume:
   *             xmin         -- Left
   *             xmax         -- Right
   *             ymin         -- Top
   *             ymax         -- Bottom
   *             zmin         -- Near
   *             zmax         -- Far
   *
   *             bloodOrTiss  -- Pass in true if should be sprouted in blood
   * 							   Pass in false if
   * should be sprouted in tissue (default)
   */
  void sproutAgent(int num, int patchType, int agentType, int xmin, int xmax,
                   int ymin, int ymax, int zmin, int zmax);

  /*
   * Description:	Function for sprouting cells in a given area/volume
   *
   * Return: void
   *
   * Parameters: num          -- Number of cells to sprout
   *             patchType    -- Type of patches of sprout on
   *             agentType    -- Type of agent to sprout
   *
   *             Physical boundaries of the sprouting area/volume:
   *             xmin         -- Left
   *             xmax         -- Right
   *             ymin         -- Top
   *             ymax         -- Bottom
   *             zmin         --
   *             zmax         --
   *
   *             bloodOrTiss  -- Pass in true if should be sprouted in blood
   *                             Pass in false if should be sprouted in tissue
   * (default)
   */
  void sproutAgentInArea(int num, int patchType, int agentType, int xmin,
                         int xmax, int ymin, int ymax, int zmin, int zmax);

  /*
   * Description:	Function for sprouting cells in the whole world
   *
   * Return: void
   *
   * Parameters: num          -- Number of cells to sprout
   *             patchType    -- Type of patches of sprout on
   *             agentType    -- Type of agent to sprout
   *             bloodOrTiss  -- Pass in true if should be sprouted in blood
   *                             Pass in false if should be sprouted in tissue
   * (default)
   */
  void sproutAgentInWorld(int num, int patchType, int agentType);

  /*
   * Description:	Counts the number of patches of a given type
   *
   * Return: int  -- Number of patches of given patch type
   *
   * Parameters: int  -- Enumic value for the patch type to count
   */
  int countPatchType(int);

  /****************************************************************
   * HELPER SUBROUTINES                                           *
   ****************************************************************/

  /*
   * Description:	Converts a length in millimeters to the number of
   * patches
   *
   * Return: The number of patches
   *
   * Parameters: mm  -- Length in millimeters
   */
  int mmToPatch(double mm);

  /*
   * Description:	Converts hours and days into ticks
   *
   * Return: The number of ticks
   *
   * Parameters: hour  -- Number of hours
   *             day   -- Number of days
   */
  static int reportTick(int hour = 0, int day = 0);

  /*
   * Description:	Determines the number of minutes elapsed
   *
   * Return: The number of minutes elapsed
   *
   * Parameters: void
   */
  static double reportMinute();

  /*
   * Description:	Determines the number of hours elapsed
   *
   * Return: The number of hours elapsed
   *
   * Parameters: void
   */
  static double reportHour();

  /** Chemistry facade (null before constructor finishes chem init). */
  ChemicalEnvironment *chemical_environment();
  const ChemicalEnvironment *chemical_environment() const;

  /** Integrated cytokine masses (from environment when available). */
  double world_total_tnf() const;
  double world_total_tgf() const;
  double world_total_il1beta() const;

  /** Integrated O2 mass */
  double world_total_o2() const;

  float chem_concentration(SpeciesId species, int patch_index) const;
  void chem_add_secretion(SpeciesId species, int patch_index,
                          float delta) const;
  float chem_concentration_channel(int concentration_channel,
                                   int patch_index) const;
  float chemotaxis_at(int patch_index) const;

  /*
   * Description:	Determines the number of days elapsed
   *
   * Return: The number of days elapsed
   *
   * Parameters: void
   */
  static double reportDay();

  /*
   * Description:	Determines the number of neighbors with given patch type
   *
   * Return: The number of neighbors with given patch type
   *
   * Parameters: ix         -- x coordinate of current patch
   *             iy         -- y coordinate of current patch
   *             iz         -- z coordinate of current patch
   *             patchType  -- patch type to count
   */
  int countNeighborPatchType(int ix, int iy, int iz, int patchType);

  /** Load scaffold seeding and alginate composition from simulation_config.json. */
  int userInput();

  // #ifdef MODEL_SCAFFOLD
  /*
   * Description: Calculate Hydrogel initial Elastic modulus, Crosslink density,
   * pore size
   *
   * Return:
   * Parameters:
   */
  void initializeCaAlg();

  /*
   * Description: Update Ca-Alg Swelling Ratio at current tick
   *
   * Return:
   * Parameters:
   */
  void updateSwellingRatio();

  /*
   * Description:Update Ca-Alg Mass Loss (% of initial mass) at current tick
   *
   * Return:
   * Parameters:
   */
  void updateMassLoss();

#ifdef PEPTIDE_BM
  /*
   * Description: Update effective stiffness E from peptide stress-relaxation
   * parameters (E_0, E_inf, t).
   */
  void updateE();
#endif

  /*
   * Description:Degrade Ca-Alg Patches and replace with immature tissue patch
   * (no new ECM produced)
   *
   * Return:
   *
   * Parameters:        numOfPatches  -- number of CaAlg patches to "degrade"
   * and be replaced with patch type tissue
   */
  void degradeCaAlg(int numOfPatches);

  /*
   * Description: Print out extra info for debugging purposes
   *
   * Return:
   * Parameters:
   */
  void debugInfo();
  // #endif

  /****************************************************************
   * OUTPUT SUBROUTINES & VISUALIZATION                           *
   ****************************************************************/

  ///*
  // * Description:	Outputs cell counts and cytokine levels from the current
  // tick to the file "Output/Output_Biomarkers.csv".
  // *              Used for testing.
  // *
  // * Return: void
  // * Parameters: void
  // */
  // void outputWorld_csv();

  /*
   * Description:	Outputs all patch assignments (patch type, agent type,
   * ECM type) to files in output directory.
   *
   * Return: void
   * Parameters: void
   */
  void patchassign_csv();

  /****************************************************************
   * STATIC VARIABLES                                             *
   ****************************************************************/

  static unsigned seed;      // Used to generate random numbers
  static bool highTNFdamage; // Whether there is high TNF damage (which results
                             // in ECM fragmentation)
  static float patchpermm; // The number of patches per millimeter in the world
  static float liveCells;
  // debug
  static int noAgeCells;     // live cells with life <= 0 (age not advancing)
  static int offGelCells;    // live cells not on a Ca-alginate patch
  static int maxDoubledCells;// live cells at or above their division limit
  //
  static float deadCells;
  static float deletedCells;
  static float prevCells;
  static int initialCaAlg; // The number of initial tissue patches

  static float E; // Effective stiffness

  //*** Oxygen-related parameters ***//
  static float initialO2;              // O2 the gel starts at (µM)
  static float mediumO2;               // medium O2 the gel is refilled toward (µM)
  static float o2OcrReference_uM;      // O2 at which configured OCRs were measured (µM; normoxia)
  static float incrementO2;            // fraction of the gap to medium O2 refilled per tick (0–1)
  static float o2Km_uM;                // Michaelis-Menten constant for O2 consumption (µM)
  static float o2HypoxiaThreshold_uM;  // below this local O2, cells only act on random ticks (µM)
  static float o2VesselDecay_mm;       // > 0: refill decays as exp(-z/λ) from the low-z face (vessel); <= 0: uniform

#ifdef PEPTIDE_BM
  static float E_0;   // Initial elastic modulus (peptide-conjugated BM)
  static float E_inf; // Equilibrium modulus (peptide-conjugated BM)
  static float t;     // Stress relaxation time (seconds)
#endif
  static float migrationMult; // migration multiplier set to a non-default value when peptide mode is on, representing the influence of diff peptide types on migration speed

  // [LOGGING] Per-decision logging (output/cell_decisions.csv).
  // Off unless "output": {"log_cell_decisions": true} is in the config.
  struct DecisionRecord {
      int tick;            // BMWorld::clock at the decision
      int stage;           // agent_t of the deciding cell (stem/progen/np)
      char event;          // 'P' = proliferation, 'D' = differentiation
      float tnf, tgf, il1; // neighbourhood means passed to the prob function
      float E;             // BMWorld::E at the decision
      float prob;          // probability (%) passed to rollDice
  };
  static bool logDecisions;
  static bool logO2Profile;   // Off unless "output": {"log_o2_profile": true}
  // One buffer per OpenMP thread; flushed and cleared each tick in write_auxiliary_outputs()
  static std::vector<std::vector<DecisionRecord>> decisionBuffers;
  static void recordDecision(const DecisionRecord& rec);

  // Crosslinked Ca-Alg Hydrogel Parameters
  //  Ca Crosslinker:
  static float Ca_Mw; // Molecular Weight
  // Alginate:
  static float Alg_Mn;        // Number Average Molecular Weight (g mol-1)
  static float totalVolumeML; //

  /* CALIBRATION Variables */
  static float thresholdTNFdamage; // The threshold for TNF damage

  /* Calibration Variables */
  enum ElasticModIdx {
    ELASTIC_INTERCEPT = 0,
    ELASTIC_CROSSLINKER_DENSITY,
    ELASTIC_ALGINATE_MOLECULAR_WEIGHT,
    ELASTIC_MOD_COUNT
  };
  static_assert(sizeof(ElasticModulusParams) / sizeof(double) == ELASTIC_MOD_COUNT,
                "ElasticModulusParams field count must match BMWorld::ElasticModIdx");
  static float ElasticMod[ELASTIC_MOD_COUNT]; // Elastic Modulus of Ca-Alg Hydrogel
  static float XLDensity[2];  // Crosslink density of Ca-Alg Hydrogel

  enum SwellRatioIdx {
    SWELL_BASELINE = 0,
    SWELL_TIME_EFFECT,
    SWELL_ALGINATE_CONCENTRATION_EFFECT,
    SWELL_TIME_CROSSLINKER_INTERACTION,
    SWELL_ALGINATE_CROSSLINKER_INTERACTION,
    SWELL_RATIO_COUNT
  };
  static_assert(sizeof(SwellRatioParams) / sizeof(double) == SWELL_RATIO_COUNT,
                "SwellRatioParams field count must match BMWorld::SwellRatioIdx");
  static float SwellRatio[SWELL_RATIO_COUNT]; // Swell Ratio of Ca-Alg Hydrogel

  enum MassLossIdx {
    MASSLOSS_BASELINE = 0,
    MASSLOSS_CROSSLINKER_EFFECT,
    MASSLOSS_TIME_EFFECT,
    MASSLOSS_CROSSLINKER_TIME_INTERACTION,
    MASS_LOSS_COUNT
  };
  static_assert(sizeof(MassLossParams) / sizeof(double) == MASS_LOSS_COUNT,
                "MassLossParams field count must match BMWorld::MassLossIdx");
  static float MassLoss[MASS_LOSS_COUNT];   // Mass loss of Ca-Alg Hydrogel

  enum PoreSizeIdx { PORE_CROSSLINKER_EFFECT = 0, PORE_BASELINE, PORE_SIZE_COUNT };
  static_assert(sizeof(PoreSizeParams) / sizeof(double) == PORE_SIZE_COUNT,
                "PoreSizeParams field count must match BMWorld::PoreSizeIdx");
  static float PoreSize[PORE_SIZE_COUNT];   // PoreSize of Ca-Alg Hydrogel

  /****************************************************************
   * CONSTANT VARIABLES                                           *
   ****************************************************************/
  double patchlength; // The length of each patch

  float pXL;       // Crosslink Density (mmol/mL)
  float Q;         // Swelling Ratio (%)
  float w;         // Mass Loss (%)
  float poreWidth; // Pore Size (um)

#ifdef PEPTIDE_BM
  string peptide; // Type of peptide used for biomaterial conjugation
#endif

  int typesOfChem; // The number of different chemicals there are in the world
  vector<float> baselineChem; // Initial amount of each chemical in the world
  ECM *worldECM;              // Pointer to array of ECM
  vector<int>
      initialCells; // Initial amount of each cell type (agent) in the world

  ArrayChain<Cell *> cells; // ArrayChain to manage all cell data
  vector<Cell *>
      *localNewCells[MAX_NUM_THREADS]; // Vector of pointers to local lists of
                                       // cell pointers to add to global list
  vector<int> initHAcenters;       // Vector of patches which can be centers for
                                   // sprouting original hyaluronan
  unsigned seeds[MAX_NUM_THREADS]; // Seeds used to generate random numbers for
                                   // each thread

  vector<float> tgfLine; // Vector to store TGF values along an x-face line from
                         // boundary to center of ABM grid
  vector<float> o2Line;  // Vector to store O2 values along an x-face line from
  // boundary to center of ABM grid

  int lineY;
  int lineZ;

  float Alg_v, Alg_wv; // Volume (mL) and final concentration (% w/v) of Alg in
                       // Ca-Alg hydrogel
  float Ca_v, Ca_wv;   // Volume (mL) and final concentration (% w/v) of Ca 3400
  float highMW_alg, lowMW_alg; // ratio components of high and low MW kDa in the
                               // alginate hydrogel

  /** Owns patch grids, registry, and per-tick diffusion. */
  std::unique_ptr<ChemicalEnvironment> chemical_environment_;

  /** Fallback tick length (minutes) if environment not initialized. */
  static constexpr double kTickIntervalMinutes = 30.0;

  double tick_interval_minutes() const;

protected:
  // --- output file hooks ---
  char *get_output_filename() override;
  void write_csv_header(std::ofstream &file) override;
  void write_data_row(std::ofstream &file,
                      std::map<std::string, int> &agent_counts,
                      std::map<std::string, float> &env_counts) override;

  // --- auxiliary output hooks ---
  void write_auxiliary_header() override;
  void write_auxiliary_outputs() override;

  // --- agent counting hooks ---
  std::vector<std::string> get_agent_type_names() override;
  void count_agent_types(std::map<std::string, int> &agent_counts) override;

  // --- agent population hooks ---
  int get_total_agent_count() override;

  // --- environment element counting hooks (e.g. ecm) ---
  std::vector<std::string> get_env_type_names() override;
  void count_env(std::map<std::string, float> &env_counts) override;

private:
  /****************************************************************
   * MAJOR SECTION SUBROUTINES - begin                            *
   ****************************************************************/

  /*
   * Description: (Stage 0)	Sprout agents on various patches.
   *
   * Return: void
   * Parameters: hours  -- Current hour in model execution
   */
  // void seedCells(float hours);

  /*
   * Description: (Stage 1) Diffuse all registry species over one tick.
   *
   * Clears d*, reads p*, writes diffusion increment into d* (cells add
   * secretion later). PDE numerics live in ChemicalEnvironment /
   * diffusion3d_core ? not in this file.
   *
   * Return: void
   * Parameters: void
   */
  void diffuseCytokines();

  /*
   * Description:	Helper function for cell execution. Execute all alive
   * chondrocytes.
   *
   * Return: void
   *
   * Parameters: void
   */
  void inline runCells();

  /*
   * Description:	(Stage 2)	Execute cell functions for all living
   * cells.
   *
   * Return: void
   *
   * Parameters: void
   */
  void executeCells();

  /*
   * Description:	(Stage 3)	Execute ECM functions.
   *
   * Return: void
   *
   * Parameters: void
   */
  void executeECMs();

  /*
   * Description:	(Stage 3)	Fragment ECM proteins if necessary.
   *
   * Return: void
   *
   * Parameters: void
   */
  void requestECMfragments();

  /*
   * Description: (Stage 4a) Commit per-tick chemical changes to patch
   * concentrations.
   *
   * For each diffusing species: p* += d* (diffusion increment + cell
   * secretion), then d* = 0. Called after executeCells() so d* holds both
   * contributions when merged.
   *
   * Return: void
   * Parameters: void
   */
  void updateChem();

  /*
   * Description: Same merge as updateChem(); CPU implementation used each tick.
   *
   * Return: void
   * Parameters: void
   */
  void updateChemCPU();

  /*
   * Description: Update O2 across boundary patches (coming in from external
   * environment). Gets called in updateChem().
   *
   * TO-DO: move this to within updateChem() using a generic
   * "apply external source" option or something
   *
   * Return: void
   * Parameters: void
   */
  void updateO2();

  /*
   * Description:	Helper function for ECM updates. Execute updates for ALL
   * ECM managers.
   *
   * Return: void
   *
   * Parameters: void
   */
  void inline executeAllECMUpdates();

  /*
   * Description:	Helper function for ECM updates. Execute request resets
   * for ALL ECM managers.
   *
   * Return: void
   *
   * Parameters: void
   */
  void inline executeAllECMResetRequests();

  /*
   * Description:	(Stage 4c)	Update ECM managers to reflect next
   * tick's states
   *
   * Return: void
   *
   * Parameters: void
   */
  void updateECMManagers();

  /*
   * Description:	(Stage 4b)	Update cells to reflect next tick's
   * states
   *
   * Return: void
   *
   * Parameters: void
   */
  void updateCells();

  /*
   * Description:	Update cells to reflect next tick's states.
   *              This is called instead of updateCells() during setup.
   *
   * Return: void
   *
   * Parameters: void
   */
  void updateCellsInitial();

  // --- output function hooks ---
  // viability and differentiation are internal calculations
  // used only in write_data_row ? not exposed as hooks
  float calculate_viability();
  float calculate_pct_differentiated(std::map<std::string, int> &agent_counts);
};

#ifdef PEPTIDE_BM
/* Experimental values for peptide biomaterial */
struct peptideCondition {
  float E_init;   // initial modulus, represents elastic portion of model
  float E_eq;     // 'equilibrium' modulus, represents viscous portion of model
  float t_stress; // stress relaxation time (t = t_half/ln(2))
  float migrationMult; // paxillan intensity relative to MAL control 
};
extern peptideCondition MAL, CHAD, hA5G26,
    IKVAV; // names of the peptide structs
// struct peptideCondition MAL, CHAD, hA5G26, IKVAV; // names of the peptide
// structs
#endif // PEPTIDE_BM

#endif /* BMWorld_H */
