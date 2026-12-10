/* 
 * File: Cell.cpp
 *
 * File Contents: Contains the Cell class.
 *
 * Author: Yvonna
 * Contributors: Caroline Shung
 *               Nuttiiya Seekhao
 *               Kimberley Trickey
 *               Meghana Munipalle
 */

#include "Cell.h"
#include "../../Chemistry/chemical_environment.h"
#include "../../enums.h"
#include <iostream>
#include <algorithm>      
#include <cmath>  

using namespace std;
int Cell::numOfCells = 0;
int Cell::o2PassCount = 0;
int Cell::o2RandomCount = 0;
int Cell::o2SkipCount = 0;
float Cell::proliferation[Cell::PROLIFERATION_COUNT] = {};
float Cell::cytokineSynthesis[Cell::CYTOKINE_SYNTHESIS_COUNT] = {};

int Stem::numOfStem = 0;
float Stem::migrationSpeed = 1; // patch/tick. Not an input parameter
float Stem::OCR = 0;
float Stem::apoptosisChance = 0;
thread_local float Stem::collagenSynthRate = 1;
thread_local float Stem::aggrecanSynthRate = 0.5;

float Stem::CaAlgMigration[Stem::MIGRATION_COUNT] = {};
float Stem::cytokineSynthesis[Stem::CYTOKINE_SYNTHESIS_COUNT] = {};
float Stem::CollagenSynth[1] = {};
float Stem::AggrecanSynth[1] = {};
float Stem::proliferation[Stem::PROLIFERATION_COUNT] = {};
float Stem::differentiation[Stem::DIFFERENTIATION_COUNT] = {};

int Progen::numOfProgen = 0; 
float Progen::migrationSpeed = 1;    // patch/tick. Not an input parameter
float Progen::OCR = 0;
float Progen::apoptosisChance = 0;
thread_local float Progen::aggrecanSynthRate = 1;

float Progen::CaAlgMigration[Progen::MIGRATION_COUNT] = {};
float Progen::cytokineSynthesis[Progen::CYTOKINE_SYNTHESIS_COUNT] = {};
float Progen::AggrecanSynth[1] = {};
//float Progen::proliferation[1] = {24}; // values are the same as Cell/Stem; can just use the equivalent params defined in Stem
float Progen::differentiation[1] = {};

ProbabilityTermParams Cell::stemProlifTerms;
ProbabilityTermParams Cell::progenProlifTerms;
ProbabilityTermParams Cell::stemDiffTerms;
ProbabilityTermParams Cell::progenDiffTerms;

float Cell::applyProbabilityTerms(float p0Percent, const ProbabilityTermParams& t,
	float meanTNF, float meanTGF) {
	if (t.tnf_coef == 0 && t.tgf_coef == 0 && t.e_exponent == 0) return p0Percent; // round 1: exact static value
	double p = std::min(std::max(p0Percent / 100.0, 1e-9), 1.0 - 1e-9);
	double z = std::log(p / (1.0 - p))
		+ t.tnf_coef * meanTNF
		+ t.tgf_coef * (meanTGF - t.tgf_ref);
	if (t.e_exponent != 0 && BMWorld::E > 0)
		z += t.e_exponent * std::log(BMWorld::E / t.e_ref);
	return static_cast<float>(100.0 / (1.0 + std::exp(-z)));
}

int NP::numOfNP = 0;
float NP::migrationSpeed = 1;    // patch/tick. Not an input parameter
float NP::OCR = 0;
float NP::apoptosisChance = 0;
thread_local float NP::collagenSynthRate = 1;
thread_local float NP::aggrecanSynthRate = 1.5;

float NP::CaAlgMigration[NP::MIGRATION_COUNT] = {};
float NP::CollagenSynth[NP::COLLAGEN_SYNTH_COUNT] = {};
float NP::AggrecanSynth[NP::AGGRECAN_SYNTH_COUNT] = {};

//DEFAULT CONSTRUCTORS
Cell::Cell() {
	cout << "default cell alloc" << endl;

	// added for debugging: print out what cell type
	//if (typeid(*this) == typeid(stem)) {
	//	cout << "cell type stem";
	//}
	//else if (typeid(*this) == typeid(progen)) {
	//	cout << "cell type progen";
	//}
	//else if (typeid(*this) == typeid(np)) {
	//	cout << "cell type np";
	//}
}

Stem::Stem() {
	cout << "default stem alloc" << endl;
}

Progen::Progen() {
	cout << "default pre-np alloc" << endl;
}

NP::NP() {
	cout << "default np alloc" << endl;
}


//CONSTRUCTORS FOR PATCH POINTERS
Cell::Cell(Patch* patchPtr) {
	this->ix[write_t] = patchPtr->indice[0];
	this->iy[write_t] = patchPtr->indice[1];
	this->iz[write_t] = patchPtr->indice[2];
	this->index[write_t] = patchPtr->index;
	this->alive[write_t] = true;
	this->realDeath[write_t] = false;
	this->doublings[write_t] = 0;


	this->activate[write_t] = false;
	//this->color[write_t] = ccell;
	this->size[write_t] = 2;
	//this->type[write_t] = cell;
	this->ix[read_t] = patchPtr->indice[0];
	this->iy[read_t] = patchPtr->indice[1];
	this->iz[read_t] = patchPtr->indice[2];
	this->index[read_t] = patchPtr->index;

	/* In OMP version, we wait to add cells at the end of the tick, whereas in serial version, cells are always added right away.
     * Thus, cells, when added in OMP, should be alive right away. */
	#ifdef _OMP
		this->alive[read_t] = true;
		this->life[read_t] = this->life[write_t];
	#else
		this->alive[read_t] = false;
		this->life[read_t] = 0;
	#endif
	this->life[write_t] = 0;
	
	this->activate[read_t] = false;
	//this->color[read_t] = ccell;
	this->size[read_t] = 2;
	//this->type[read_t] = cell;
}

Stem::Stem(Patch* patchPtr) : Cell(patchPtr) {
	this->alive[write_t] = true;
	this->realDeath[write_t] = false;
	this->doublings[write_t] = 0;
	this->color[write_t] = cstem;
	this->type[write_t] = stem;

	this->doublings[read_t] = 0;
	this->color[read_t] = cstem;
	this->type[read_t] = stem;
}

Progen::Progen(Patch* patchPtr) : Cell(patchPtr) {
	this->alive[write_t] = true;
	this->realDeath[write_t] = false;
	this->doublings[write_t] = 0;
	this->color[write_t] = cprogen;
	this->type[write_t] = progen;

	this->doublings[read_t] = 0;
	this->color[read_t] = cprogen;
	this->type[read_t] = progen;
}

NP::NP(Patch* patchPtr) : Cell(patchPtr) {
	this->alive[write_t] = true;
	this->realDeath[write_t] = false;
	this->doublings[write_t] = 0;
	this->color[write_t] = cnp;
	this->type[write_t] = np;

	this->doublings[read_t] = 0;
	this->color[read_t] = cnp;
	this->type[read_t] = np;

	#ifndef MODEL_SCAFFOLD
		// Unactivated chondrocytes live for 5 to 11 days. 0 corresponds to hours:
		if (Agent::agentWorldPtr->clock == 0) this->life[write_t] = BMWorld::reportTick(0, rand() % 12);
		else this->life[write_t] = BMWorld::reportTick(0, 5 + rand() % 7);
	#else
		//this->life[write_t] = BMWorld::reportTick(0, 5 + rand() % 7);
	this->life[write_t] = 0;
	#endif
}

//CONSTRUCTORS WITH COORDINATES
Cell::Cell(int x, int y, int z) {
	this->ix[write_t] = x;
	this->iy[write_t] = y;
	this->iz[write_t] = z;
	this->index[write_t] = x + y*nx + z*nx*ny;
	this->alive[write_t] = true;
	this->realDeath[write_t] = false;
	this->doublings[write_t] = 0;

	//#ifndef MODEL_SCAFFOLD
	//	// Unactivated chondrocytes live for 5 to 11 days. 0 corresponds to hours.
	//	if (Agent::agentWorldPtr->clock == 0) this->life[write_t] = BMWorld::reportTick(0, rand()%12);
	//	else this->life[write_t] = BMWorld::reportTick(0, 5 + rand()%7);
	//#else
	//	this->life[write_t] = BMWorld::reportTick(0, 5 + rand()%7);
	//#endif

	this->life[write_t] = 0;

	this->activate[write_t] = false;
	this->color[write_t] = ccell;
	this->size[write_t] = 2;
	this->type[write_t] = cell;

  /* In OMP version, we wait to add cells at the end of the tick, whereas in serial version, cells are always added right away.
   * Thus, cells, when added in OMP, should be alive right away. */
	#ifdef _OMP
		this->ix[read_t] = x;
		this->iy[read_t] = y;
		this->iz[read_t] = z;
		this->index[read_t] = x + y*nx + z*nx*ny;
		this->alive[read_t] = true;
		this->life[read_t] = this->life[write_t];
		this->activate[read_t] = false;
		this->color[read_t] = ccell;
		this->size[read_t] = 2;
		this->type[read_t] = cell;
		this->doublings[write_t] = 0;
	#else
		this->ix[read_t] = x;
		this->iy[read_t] = y;
		this->iz[read_t] = z;
		this->index[read_t] = x + y*nx + z*nx*ny;
		this->alive[read_t] = true;
		this->life[read_t] = 0;
		this->activate[read_t] = false;
		this->color[read_t] = ccell;
		this->size[read_t] = 2;
		this->type[read_t] = cell;
		this->doublings[write_t] = 0;
	#endif
	///* Added by MM to check types of cell stages and add to respective counters: */
	//if (typeid(*this) == typeid(Stem)) {
	//	Stem::numOfStem++;
	//}
	//else if (typeid(*this) == typeid(Progen)) {
	//	Progen::numOfProgen++;
	//}
	//else if (typeid(*this) == typeid(NP)) {
	//	NP::numOfNP++;
	//}
	//Cell::numOfCells++;  
}

Stem::Stem(int x, int y, int z) : Cell(x, y, z) {
	this->type[write_t] = stem;
	this->type[read_t] = stem;
	this->color[write_t] = cstem;
	this->color[read_t] = cstem;
}

Progen::Progen(int x, int y, int z) : Cell(x, y, z) {
	this->type[write_t] = progen;
	this->type[read_t] = progen;
	this->color[write_t] = cprogen;
	this->color[read_t] = cprogen;
}

NP::NP(int x, int y, int z) : Cell(x, y, z) {
	this->type[write_t] = np;
	this->type[read_t] = np;
	this->color[write_t] = cnp;
	this->color[read_t] = cnp;
}

//DESTRUCTORS
Cell::~Cell() {}

Stem::~Stem() {}

Progen::~Progen() {}

NP::~NP() {}

//CELL FUNCTIONS
void Cell::cellFunction() {
	// Calls the individual cell stage functions
	int in = this->index[read_t];
	if (this->alive[read_t] == false) return;

	// Local O2 as a concentration: fmol per patch / patch volume (L) -> µM (x 1e-9)
	const double patchVol_L = (BMWorld::totalVolumeML / (Agent::nx * Agent::ny * Agent::nz)) / 1000.0;
	// Local O2 after this tick's diffusion (stored level + diffusion increment), so a
	// cell's own consumption from last tick has already spread out before it's read
	const SpeciesChannelViews ov = Agent::chemicalEnvironment()->channels(o2);
	const int x = this->ix[read_t], y = this->iy[read_t], z = this->iz[read_t];
	const int nx = Agent::nx, ny = Agent::ny, nz = Agent::nz;
	float sumO2 = 0.f; int nO2 = 0;
	for (int dZ = -1; dZ <= 1; dZ++)
		for (int dY = -1; dY <= 1; dY++)
			for (int dX = -1; dX <= 1; dX++) {
				if (x + dX < 0 || x + dX >= nx || y + dY < 0 || y + dY >= ny || z + dZ < 0 || z + dZ >= nz) continue;
				const int j = (x + dX) + (y + dY) * nx + (z + dZ) * nx * ny;
				sumO2 += ov.concentration[j] + ov.diffused[j];
				nO2++;
			}
	const float meanO2 = sumO2 / nO2;
	const float patchO2 = ov.concentration[in] + ov.diffused[in];
	const float o2_uM = std::max(0.0f, static_cast<float>(0.5 * (meanO2 + patchO2) / patchVol_L * 1e-9));

	const bool random_act = rollDice(20);   // cells may still act by chance when hypoxic
	const bool o2ok = o2_uM > BMWorld::o2HypoxiaThreshold_uM;

	if (o2ok) {
#ifdef _OMP
#pragma omp atomic
#endif
		Cell::o2PassCount++;
	}
	else if (random_act) {
#ifdef _OMP
#pragma omp atomic
#endif
		Cell::o2RandomCount++;
	}
	else {
#ifdef _OMP
#pragma omp atomic
#endif
		Cell::o2SkipCount++;
	}
	if (o2ok || random_act) {
		this->proliferate();
		this->differentiate();
		this->cellSniff();
		this->ecm_synthesis();
		this->cytokine_synthesis();
		this->apoptose();
	}

	// last thing to do: increase age + 1 tick
	if (this->life[read_t] >= 0) {
		this->life[write_t] = this->life[read_t] + 1;
	}

	// Every live cell consumes O2 every tick, scaled by local O2 (Michaelis-Menten)
	this->consumeO2(o2_uM);
}

void Cell::consumeO2(float o2_uM) {
	const float Km = BMWorld::o2Km_uM;
	const float Cref = BMWorld::o2OcrReference_uM;   // O2 at which OCR was measured
	// Scale so that consumption equals the configured OCR at the reference (normoxic) O2
	const float scale = (o2_uM / (Km + o2_uM)) / (Cref / (Km + Cref));
	const float total = this->get_OCR() * scale;   // fmol this tick
	if (total <= 0.0f) return;

	const int x = this->ix[read_t], y = this->iy[read_t], z = this->iz[read_t];
	const int nx = Agent::nx, ny = Agent::ny, nz = Agent::nz;

	// Spread evenly over the cell's own patch and in-bounds neighbors (each counted once)
	int targets[27], n = 0;
	for (int dZ = -1; dZ <= 1; dZ++)
		for (int dY = -1; dY <= 1; dY++)
			for (int dX = -1; dX <= 1; dX++) {
				if (x + dX < 0 || x + dX >= nx || y + dY < 0 || y + dY >= ny || z + dZ < 0 || z + dZ >= nz) continue;
				targets[n++] = (x + dX) + (y + dY) * nx + (z + dZ) * nx * ny;
			}

	const float share = total / n;
	for (int i = 0; i < n; i++)
		this->addPatchChemSecretion(o2, targets[i], -share);
}

void Cell::cellSniff() {
	int in = this->index[read_t];

	// gets migration speed from correct hook function
	float speed = get_migration_speed();

	if ((Agent::agentPatchPtr[in]).inDamzone == true) {
		if (rollDice(80) && this->moveTowardChemotaxis() == true){
			#ifdef MODEL_SCAFFOLD
			if (speed >= 1) {
				// Move up to "migrationSpeed" patches per tick:
				for (int dx = 0; dx < speed; dx++) this->wiggle();
			}
		// If cell is not actively migrating, consider chance of moving to next patch:
		} else if(rollDice(0.25)){		
			this->wiggle(); 
		}
		#else
			this->wiggle();
		#endif

	} else {
		// not in damage zone
#ifdef MODEL_SCAFFOLD
		if (speed >= 1) {
			for (int dx = 0; dx < speed; dx++) this->wiggle();
		}
		else if (rollDice(0.25)) {
			this->wiggle();
		}
#else
		this->wiggle();
#endif
	}

	// TGF can excite NP cell and overcome gradient: //NOTE MM: double check this for MSCs
	if (can_tgf_excite()) {
#ifdef MODEL_SCAFFOLD
		if (speed >= 1) {
			for (int dx = 0; dx < speed; dx++) this->wiggle(); // Move up to "migrationSpeed" patches per tick:
		}
		else if (rollDice(0.25)) {
			this->wiggle(); // If cell is not actively migrating, consider chance of moving to next patch: 	
		}
#else
		this->wiggle();
#endif
	}
}

void Cell::die() {
	int in = this->index[read_t];
	Agent::agentPatchPtr[in].clearOccupied();
	Agent::agentPatchPtr[in].occupiedby[write_t] = nothing;
	this->alive[write_t] = false;
	this->life[write_t] = 0;
}

void Cell::apoptose() {
#ifdef CALIBRATION
	float chance = get_apoptosis_chance();
#else
	float chance = 1; // from Netlogo model
#endif
	if (rollDice(chance)) {
		if (BMWorld::logDecisions) { // [LOGGING]
			BMWorld::recordDecision({ static_cast<int>(Agent::agentWorldPtr->clock), this->type[read_t], 'A',
				this->meanNeighborConcentration(TNF), this->meanNeighborConcentration(TGF),
				this->meanNeighborConcentration(IL1beta), BMWorld::E, chance });
		}
		this->realDeath[write_t] = true;
		this->die();
	}
}

void Cell::copyAndInitialize(Agent* original, int dx, int dy, int dz) {
	int in = this->index[read_t];

	// Initializes location of new Cell relative to original agent:
	this->ix[write_t] = original->getX() + dx;
	this->iy[write_t] = original->getY() + dy;
	this->iz[write_t] = original->getZ() + dz;
	this->index[write_t] = this->ix[write_t] + this->iy[write_t]*Agent::nx + this->iz[write_t]*Agent::nx*Agent::ny;
  	
	// Initializes new Cell:
	this->alive[read_t] = true;
	this->life[read_t] = 0; // 0 corresponds to ticks
	this->activate[read_t] = false;
	this->color[read_t]= ccell;
	this->size[read_t] = 2;
	this->type[read_t] = cell;
	this->alive[write_t] = true;
	this->life[write_t] = this->life[read_t];
	this->activate[write_t] = false;
	this->color[write_t]= ccell;
	this->size[write_t] = 2;
	this->type[write_t] = cell;

	Cell::numOfCells++;

  	// Assigns new Cell to this patch if it is unoccupied:
	if (Agent::agentPatchPtr[in].isOccupied() == false) {
		Agent::agentPatchPtr[in].setOccupied();
		Agent::agentPatchPtr[in].occupiedby[write_t] = this->type[read_t];
	} else {
		cout << "error in hatching and initialization!!!" << dx << " " << dy << endl;
	}
}

void Cell::proliferate() {
	int in = this->index[read_t];
	if (!(this->life[read_t] > 0 && this->life[read_t] % static_cast<int>(Cell::proliferation[Cell::PROLIFERATION_HOURS_BETWEEN]) == 0)) return; // check for 24-hour mark (of the cell's life) to try division
	if (!isProliferative()) return; // check if cell is proliferative; i.e., under the max # of divisions for its type

	// calculating local cytokines
	float meanTNF = this->meanNeighborConcentration(TNF);
	float meanTGF = this->meanNeighborConcentration(TGF);
	float meanIL1 = this->meanNeighborConcentration(IL1beta);

	float prob = get_prolif_prob(meanTGF, meanIL1, meanTNF); // get the proliferation probability for the cell type

	if (BMWorld::logDecisions) { // [LOGGING]
		BMWorld::recordDecision({ static_cast<int>(Agent::agentWorldPtr->clock), this->type[read_t], 'P',
			meanTNF, meanTGF, meanIL1, BMWorld::E, prob });
	}

	if (rollDice(prob)) {
		this->hatchnewcell(1, this->type[read_t]);
		this->doublings[write_t] = this->doublings[read_t] + 1;
		return;
	}
}

void Cell::differentiate() {
	int in = this->index[read_t];
	if (!(this->life[read_t] > 0 && this->life[read_t] % static_cast<int>(Stem::differentiation[Stem::DIFFERENTIATION_HOURS_BETWEEN_ATTEMPTS]) == 0)) return; // check for 48-hour mark (of the cell's life) to try differentiation
	if (!isProliferative()) {
		return;
	}

	// calculating local cytokines
	float meanTNF = this->meanNeighborConcentration(TNF);
	float meanTGF = this->meanNeighborConcentration(TGF);
	float meanIL1 = this->meanNeighborConcentration(IL1beta);

	float prob = get_diff_prob(meanTGF, meanIL1, meanTNF);
	int daughterType = get_daughter_type();
	if (daughterType == -1) return; // base Cell has no daughter type; skip 

	if (BMWorld::logDecisions) { // [LOGGING]
		BMWorld::recordDecision({ static_cast<int>(Agent::agentWorldPtr->clock), this->type[read_t], 'D',
			meanTNF, meanTGF, meanIL1, BMWorld::E, prob });
	}

	if (rollDice(prob)) {
		if (rollDice(Stem::differentiation[Stem::DIFFERENTIATION_DIVISION_PROBABILITY] * 100)) {
			// differentiation with division (adds one cell)
			if (rollDice(Stem::differentiation[Stem::DIFFERENTIATION_ASYMMETRIC_PROBABILITY] * 100)) { // asymmetric; more likely
				this->hatchnewcell(1, daughterType);
			}
			else { // symmetric; less likely
				Agent::agentPatchPtr[in].clearOccupied();
				Agent::agentPatchPtr[in].occupiedby[write_t] = nothing;

				this->hatchnewcell(1, daughterType, 1); // 'change' cell here to next cell stage
				this->doublings[write_t] = this->doublings[read_t] + 1;
				this->hatchnewcell(1, daughterType); // create new cell in next stage nearby
				this->die(); // 'kill' current cell
			}
		}
		else {
			// differentiation without division: the cell changes type in place (no new cell)
			Agent::agentPatchPtr[in].clearOccupied();
			Agent::agentPatchPtr[in].occupiedby[write_t] = nothing;

			this->hatchnewcell(1, daughterType, 1); // next-stage cell in this cell's place
			this->die(); // remove the original
		}
	}
}

void Cell::ecm_synthesis() {
	int in = this->index[read_t];

	// Calculates chemical gradients and patch chemical concentrations:
	float meanTNF = this->meanNeighborConcentration(TNF);
	float meanTGF = this->meanNeighborConcentration(TGF);
	float meanIL1 = this->meanNeighborConcentration(IL1beta);
	float patchTNF = this->patchChemConcentration(TNF, in);
	float patchTGF = this->patchChemConcentration(TGF, in);
	float patchIL1beta = this->patchChemConcentration(IL1beta, in);

	// Location of agent in x,y,z dimensions of world.
	int x = this->ix[read_t];
	int y = this->iy[read_t];
	int z = this->iz[read_t];

	// Number of patches in x,y,z dimensions of world
	int nx = Agent::nx;
	int ny = Agent::ny;
	int nz = Agent::nz;

	int neighborCount = 0;
	// Count number of patches of neighbors inside world dimensions:
	for (int dZ = -1; dZ <= 1; dZ++) {
		for (int dY = -1; dY <= 1; dY++) {
			for (int dX = -1; dX <= 1; dX++) {
				if (x + dX < 0 || x + dX >= nx || y + dY < 0 || y + dY >= ny || z + dZ < 0 || z + dZ >= nz) continue;
				int in = (x + dX) + (y + dY) * nx + (z + dZ) * nx * ny;
				if (Agent::agentPatchPtr[in].type[read_t] == CaAlg) neighborCount++;
			}
		}
	}

	// Calculate total volume of surrounding patches to check for cytokine thresholds
	float patchVolume = BMWorld::totalVolumeML / (nx * ny * nz);
	//int neighbors = BMWorld::countNeighborPatchType(x, y, z, CaAlg);
	float patchesVolume = patchVolume * neighborCount;

	calculate_ecm_synth_rates(meanTGF, meanIL1, meanTNF, patchesVolume);
	create_ecm(meanTGF, meanIL1, meanTNF);
}

void Cell::cytokine_synthesis() {
	int in = this->index[read_t];

	// Calculates patch chemical concentrations:
	float patchTNF = this->patchChemConcentration(TNF, in);
	float patchTGF = this->patchChemConcentration(TGF, in);
	float patchIL1beta = this->patchChemConcentration(IL1beta, in);

	create_cytokines(patchTGF, patchIL1beta, patchTNF);
}

void Cell::calculate_ecm_synth_rates(float meanTGF, float meanIL1, float meanTNF, float patchesVolume) {}

void Cell::create_ecm(float meanTGF, float meanIL1, float meanTNF) {}

void Cell::makeOCollagen(float meanTGF, float meanIL1) {
	int read_index;

	// Check if the location has been modified in this tick
	if (isModified(this->index)) {
		read_index = write_t;  // If it has, work off of the intermediate value
	}
	else {
		read_index = read_t;  // If it has NOT, work off of the original value
	}

	int dx, dy, dz;

	// Location of cell in x,y,z dimensions of world.
	int x = this->ix[read_index];
	int y = this->iy[read_index];
	int z = this->iz[read_index];

	// Number of patches in x,y,z dimensions of world
	int nx = Agent::nx;
	int ny = Agent::ny;
	int nz = Agent::nz;
	int randInt, target, in;
	vector <int> neighbors;

	// Make a list of neighboring patches
#ifndef MODEL_3D
	for (int i = 9; i < 18; i++) {
#else
	for (int i = 0; i < 27; i++) {
#endif
		dx = Agent::dX[i];
		dy = Agent::dY[i];
		dz = Agent::dZ[i];
		in = (x + dx) + (y + dy) * nx + (z + dz) * nx * ny;

		// Try a new neighboring patch if this one is outside the world dimensions:
		if (x + dx < 0 || x + dx >= nx || y + dy < 0 || y + dy >= ny || z + dz < 0 || z + dz >= nz) continue;

		// Add the valid neighboring patch to the list:
		neighbors.push_back(i);
	}

	// Target a random damaged neighboring patch, if there are any.
	if (neighbors.size() > 0) {
		int tid = 0;
#ifdef _OMP
		tid = omp_get_thread_num();     // Get thread id in order to access the seed that belongs to this thread
#endif

		randInt = rand_r(&(agentWorldPtr->seeds[tid])) % neighbors.size();
		target = neighbors[randInt];
		dx = Agent::dX[target];
		dy = Agent::dY[target];
		dz = Agent::dZ[target];

		// Move to new patch and sprout ocollagen
		in = (x + dx) + (y + dy) * nx + (z + dz) * nx * ny;

#ifdef _OMP
		#pragma omp atomic
#endif
		Agent::agentECMPtr[in].ocollagen[write_t] += 1;
#ifdef OPT_ECM
		Agent::agentECMPtr[in].set_dirty();
#endif
	}
}

void Cell::makeOAggrecan(float meanTNF, float meanTGF, float meanIL1) {
	int read_index;
	// Check if the location has been modified in this tick:
	if (isModified(this->index)) {
		read_index = write_t;		// If it has, work off of the intermediate value
	} else {
		read_index = read_t;		// If it has NOT, work off of the original value
	}

	int dx, dy, dz;

  	// Location of cell in x,y,z dimensions of world.
	int x = this->ix[read_index];
	int y = this->iy[read_index];
	int z = this->iz[read_index];

  	// Number of patches in x,y,z dimensions of world
	int nx = Agent::nx;
	int ny = Agent::ny;
	int nz = Agent::nz;
	int randInt, target, in;
	vector <int> neighbors;

	// Make a list of neighboring patches
	#ifndef MODEL_3D
	for (int i = 9; i < 18; i++) {
	#else
	for (int i = 0; i < 27; i++) {
	#endif
		dx = Agent::dX[i];
		dy = Agent::dY[i];
		dz = Agent::dZ[i];
		in = (x + dx) + (y + dy) * nx + (z + dz) * nx * ny;

		// Try a new neighboring patch if this one is outside the world dimensions:
		if (x + dx < 0 || x + dx >= nx || y + dy < 0 || y + dy >= ny || z + dz < 0 || z + dz >= nz) continue;

		// Add the valid neighboring patch to the list:
		neighbors.push_back(i);
	}
	
	// Target a random neighboring patch, if there are any.
	if (neighbors.size() > 0) {
		int tid = 0;
#ifdef _OMP
		tid = omp_get_thread_num();     // Get thread id in order to access the seed that belongs to this thread
#endif

		randInt = rand_r(&(agentWorldPtr->seeds[tid])) % neighbors.size();
		target = neighbors[randInt];
		dx = Agent::dX[target];
		dy = Agent::dY[target];
		dz = Agent::dZ[target];

		// Move to new patch and sprout oaggrecan
		in = (x + dx) + (y + dy) * nx + (z + dz) * nx * ny;

#ifdef _OMP
#pragma omp atomic
#endif
		Agent::agentECMPtr[in].oaggrecan[write_t] += 1;
#ifdef OPT_ECM
		Agent::agentECMPtr[in].set_dirty();
#endif
	}
}

void Cell::create_cytokines(float patchTGF, float patchIL1beta, float patchTNF) {}

bool Cell::isProliferative() {
	return this->doublings[read_t] < get_max_doublings();
}

int Cell::stochasticRound(float x) {
	int whole = static_cast<int>(floor(x));
	return whole + (rollDice(100.0f * (x - whole)) ? 1 : 0);
}

int Cell::get_max_doublings() { return 50; } //base default

float Cell::get_prolif_prob(float meanTGF,
	float meanIL1,
	float meanTNF) { return 10; } //base default

int Cell::get_daughter_type() { return -1; } // sentinel 'no type'

float Cell::get_diff_prob(float meanTGF,
	float meanIL1,
	float meanTNF) { return 5; } // base default

float Cell::get_migration_speed() { return 0; }

float Cell::get_apoptosis_chance() { return 1; }

float Cell::get_OCR() { return 0; }

void Cell::hatchnewcell(int number, int agentType, int here) {
	int newcells = 0;
	int lx = 0;
	int ly = 0;
	int lz = 0;
	int in = 0;

	// Location of cell in x,y,z dimensions of the world
	int x = this->ix[read_t];
	int y = this->iy[read_t];
	int z = this->iz[read_t];

	// Number of patches in x,y,z dimensions of world
	int nx = Agent::nx;
	int ny = Agent::ny;
	int nz = Agent::nz;

	// Shuffle neighboring patches and go through them in a random order:
#ifdef MODEL_3D
	random_shuffle(&Agent::neighbor[0], &Agent::neighbor[26]);
	for (int i = 0; i < 27 && newcells < number; i++) {
#else
	random_shuffle(&Agent::neighbor[0], &Agent::neighbor[7]);
	for (int i = 0; i < 8 && newcells < number; i++) {
#endif
		if (here == 0) { // Default option; hatching on number of neighboring patches
			// Distance away from target neighboring patch in x,y,z dimensions
			int dx = Agent::dX[neighbor[i]];
			int dy = Agent::dY[neighbor[i]];
			int dz = Agent::dZ[neighbor[i]];

			// bound check before computing index
			if (x + dx < 0 || x + dx >= nx ||
				y + dy < 0 || y + dy >= ny ||
				z + dz < 0 || z + dz >= nz) continue;

			// Patch row major index of target neighboring patch:
			in = (x + dx) + (y + dy) * nx + (z + dz) * nx * ny;

			if (Agent::agentPatchPtr[in].isOccupied()) continue;

			// Hatching coordinates:
			lx = x + dx;
			ly = y + dy;
			lz = z + dz;

			// Try a new target neighboring patch if this one is not inside the world dimensions, or is occupied.
			if (x + dx < 0 || x + dx >= nx || y + dy < 0 || y + dy >= ny || z + dz < 0 || z + dz >= nz) continue;
			int targetType = agentPatchPtr[in].type[read_t];
		}
		else { // here == 1; option to hatch a new cell on current patch
			in = this->getIndex();

			// Hatching coordinates:
			lx = x;
			ly = y;
			lz = z;
		}
		// Create a new cell of agentType at the valid target neighboring patch:
		Cell* newcell = nullptr;
		switch (agentType) {
		case stem:
		{
			newcell = new Stem(lx, ly, lz);
		}
		break;
		case progen:
		{
			newcell = new Progen(lx, ly, lz);
		}
		break;
		case np:
		{
			newcell = new NP(lx, ly, lz);
		}
		break;
		}
		newcells++;

		// Update target neighboring patch as occupied:
		Agent::agentPatchPtr[in].setOccupied();
		Agent::agentPatchPtr[in].occupiedby[write_t] = agentType;

		/* If executing OMP version, add the pointer to this new cell to the thread-local list first.
	* BMWorld::UpdateCells() will take care of putting it in the global list at the end
	*/
#ifdef _OMP
		int tid = omp_get_thread_num();
		Agent::agentWorldPtr->localNewCells[tid]->push_back(newcell);
#else
	// If executing serial version, add the pointer to this new cell to the global list right away
		Agent::agentWorldPtr->cells.addData(newcell, DEFAULT_TID);
#endif
		newcell->wiggle();
	}
}

/* -------------------------------------------------------------------------- */
/*                                    STEM                                    */
/* -------------------------------------------------------------------------- */

int Stem::get_max_doublings() { return 100; }

float Stem::get_prolif_prob(float meanTGF,
	float meanIL1,
	float meanTNF) {

	int TGFrelated = 0;

#ifdef CALIBRATION
	if (meanTGF <= Stem::proliferation[Stem::PROLIFERATION_TGF_THRESHOLD]) {
#else  
	if (meanTGF <= 10) {
#endif
		TGFrelated = 1;  // Low TGF (0.1-1ng) stimulate proliferation and attraction. 
	}
	else {
		TGFrelated = -1; // High TGF (1-10ng) inhibits proliferation. 
	}

#ifdef CALIBRATION
	float prolif = applyProbabilityTerms(Stem::proliferation[Stem::PROLIFERATION_STATIC_PROBABILITY], Cell::stemProlifTerms, meanTNF, meanTGF); //testing
	//float prolif = log10(1 - Stem::proliferation[Stem::PROLIFERATION_TNF_EFFECT] * meanTNF - Stem::proliferation[Stem::PROLIFERATION_IL1BETA_EFFECT] * meanIL1 + TGFrelated * meanTGF - Stem::proliferation[Stem::PROLIFERATION_ELASTICITY_EFFECT] * BMWorld::E);
#else  
	float prolif = log10(1 + meanTNF + meanIL1 + TGFrelated * meanTGF);
#endif  
	
	return prolif;
}

int Stem::get_daughter_type() { return progen; }

float Stem::get_diff_prob(float meanTGF,
	float meanIL1,
	float meanTNF) {

	return applyProbabilityTerms(Stem::differentiation[Stem::DIFFERENTIATION_STATIC_PROBABILITY], Cell::stemDiffTerms, meanTNF, meanTGF); //testing
	//return (Stem::differentiation[Stem::DIFFERENTIATION_BASELINE_PROBABILITY]*100) + (Stem::differentiation[Stem::DIFFERENTIATION_TGF_EFFECT] * meanTGF);
	
}

void Stem::calculate_ecm_synth_rates(float meanTGF, float meanIL1, float meanTNF, float patchesVolume) {
#ifdef CALIBRATION
	Stem::collagenSynthRate = (Stem::CollagenSynth[0]
		+ (log(1 + meanTGF) / (1 + meanTNF + meanIL1))) / 48.0; // convert rate of pg/cell/day to pg/cell/tick by dividing by # of ticks per day

	if (meanTGF < (Stem::AggrecanSynth[0] * patchesVolume)) {
		Stem::aggrecanSynthRate = Stem::collagenSynthRate / 1.2;
	}
	else {
		Stem::aggrecanSynthRate = Stem::collagenSynthRate * 1.2;
	}
#else
	Stem::collagenSynthRate = (10
		+ (log10(1 + meanTGF) / (1 + meanTNF + meanIL1))) / 48.0;

	if (meanTGF < 100000) {
		Stem::aggrecanSynthRate = Stem::collagenSynthRate / 1.2;
	}
	else {
		Stem::aggrecanSynthRate = Stem::collagenSynthRate * 1.2;
	}
#endif
}

void Stem::create_ecm(float meanTGF, float meanIL1, float meanTNF) {
	int in = this->index[read_t];
	int tid = 0;

#ifdef _OMP
	tid = omp_get_thread_num();
#endif
	unsigned int* seed = &(agentWorldPtr->seeds[tid]);

	// Round each rate up or down; P(rounding up) = fractional part of rate
	int nCol = (int)Stem::collagenSynthRate;
	if ((float)rand_r(seed) / RAND_MAX < Stem::collagenSynthRate - nCol) nCol++;
	int nAgg = (int)Stem::aggrecanSynthRate;
	if ((float)rand_r(seed) / RAND_MAX < Stem::aggrecanSynthRate - nAgg) nAgg++;

#ifdef MODEL_SCAFFOLD
	if (Agent::agentPatchPtr[in].type[read_t] == CaAlg) {
		// loops based on synth rates calculated in calculate_ecm_synth_rates()
		for (int i = 0; i < nCol; i++)
			this->makeOCollagen(meanTGF, meanIL1);
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
	else {
		for (int i = 0; i < nCol; i++)
			this->makeOCollagen(meanTGF, meanIL1);
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
#else
	for (int i = 0; i < nCol; i++)
		this->makeOCollagen(meanTGF, meanIL1);
	for (int i = 0; i < nAgg; i++)
		this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
#endif
}

void Stem::create_cytokines(float patchTGF, float patchIL1beta, float patchTNF) {
	int in = this->index[read_t];
	// Change in chemicals due to cells:
#ifdef CALIBRATION
	this->addPatchChemSecretion(TGF, in, Stem::cytokineSynthesis[Stem::CYTOKINE_TGF_BASELINE] + Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TGF] * (patchTGF)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_IL1BETA] * (patchIL1beta)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TNF] * (patchTNF));//this->addPatchChemSecretion(TGF, in,  Chondrocyte::cytokineSynthesis[0] + Chondrocyte::cytokineSynthesis[1]*(1 + Chondrocyte::cytokineSynthesis[2]*patchTNF);
	//this->addPatchChemSecretion(TGF, in, 0; //DEBUG : constant TGF
	this->addPatchChemSecretion(TNF, in, Stem::cytokineSynthesis[Stem::CYTOKINE_TNF_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_IL1BETA] * ((patchIL1beta) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(TNF, in, Chondrocyte::cytokineSynthesis[3] + Chondrocyte::cytokineSynthesis[4]/(1 + patchTGF*Chondrocyte::cytokineSynthesis[5]);
	//this->addPatchChemSecretion(TNF, in, 0; //DEBUG : constant TNF
	this->addPatchChemSecretion(IL1beta, in, Stem::cytokineSynthesis[Stem::CYTOKINE_IL1BETA_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TNF] * ((patchTNF) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(IL1beta, in, Chondrocyte::cytokineSynthesis[6] + (Chondrocyte::cytokineSynthesis[7]*patchTNF)/(Chondrocyte::cytokineSynthesis[8] + Chondrocyte::cytokineSynthesis[9]*patchTGF);
#else
	this->addPatchChemSecretion(TGF, in, 5 + (2.25 * patchTGF + 1.3 * patchIL1beta + 5.11 * patchTNF));//9.98 + 2.58*patchTGF + 5.11*patchTNF;				//2.11 + 3.7*patchTGF;
	this->addPatchChemSecretion(TNF, in, 0 + (2.42 * patchIL1beta) / (1 + 4.22 * patchTGF));//5.16 + (2.42*patchIL1beta)/(1 + 4.22*patchTGF);	//2.4*patchIL1beta + 4.8/(1 + 1.27*patchTGF);		
	this->addPatchChemSecretion(IL1beta, in, 0 + (5.43 * patchTNF) / (1 + 3.26 * patchTGF));//2.11 + (5.43*patchTNF)/(1 + 3.26*patchTGF);		//4;
#endif
}

float Stem::get_migration_speed() {
#ifdef CALIBRATION
	float migration_ummin = BMWorld::migrationMult * (Stem::CaAlgMigration[Stem::MIGRATION_ELASTICITY_EFFECT] * log(BMWorld::E) + Stem::CaAlgMigration[Stem::MIGRATION_BASELINE_SPEED]); // um/min
#else
	float migration_ummin = 0.1096 * log(BMWorld::E) + 0.35; // um/min //float migration_ummin =  0.1213*log10(Agent::agentWorldPtr->E) + 0.223; // um/min
#endif
	migration_ummin = std::max(0.0f, migration_ummin); // no negative speeds
	Stem::migrationSpeed = migration_ummin * 30 / (Agent::agentWorldPtr->patchlength * 1000);
	//cout << "        Stem cell migration Speed (patch/tick) = " << stochasticRound(Stem::migrationSpeed) << endl;
	return stochasticRound(Stem::migrationSpeed);
}

float Stem::get_apoptosis_chance() {
	return Stem::apoptosisChance;
}

float Stem::get_OCR() {
	return Stem::OCR / 2; // convert fmol/cell/h to fmol/cell/tick
}

/* -------------------------------------------------------------------------- */
/*                                PROGENITOR                                  */
/* -------------------------------------------------------------------------- */
int Progen::get_max_doublings() { return 65; }

float Progen::get_prolif_prob(float meanTGF,
	float meanIL1,
	float meanTNF) {

#ifdef CALIBRATION
	float prolif = applyProbabilityTerms(Stem::proliferation[Stem::PROLIFERATION_STATIC_PROBABILITY], Cell::progenProlifTerms, meanTNF, meanTGF); // stem static prob, own terms //testing
	//float prolif = log10(1 + meanTNF - meanIL1 + meanTGF);
#else  
	float prolif = log10(1 + meanTNF - meanIL1 + meanTGF);
#endif 

	return prolif;
}

int Progen::get_daughter_type() { return np; }

float Progen::get_diff_prob(float meanTGF,
	float meanIL1,
	float meanTNF) {

	return applyProbabilityTerms(Progen::differentiation[Progen::DIFFERENTIATION_STATIC_PROBABILITY], Cell::progenDiffTerms, meanTNF, meanTGF); //testing
}

void Progen::calculate_ecm_synth_rates(float meanTGF, float meanIL1, float meanTNF, float patchesVolume) {
#ifdef CALIBRATION
	Progen::aggrecanSynthRate = (Progen::AggrecanSynth[0]
		+ (log(1 + meanTGF) / (1 + meanTNF + meanIL1))) / 48.0; // convert rate of pg/cell/day to pg/cell/tick by dividing by # of ticks per day
#else
	Progen::aggrecanSynthRate = Progen::AggrecanSynth[0] / 48.0;
#endif
}

void Progen::create_ecm(float meanTGF, float meanIL1, float meanTNF) {
	int in = this->index[read_t];
	int tid = 0;

#ifdef _OMP
	tid = omp_get_thread_num();
#endif
	unsigned int* seed = &(agentWorldPtr->seeds[tid]);

	// Round each rate up or down; P(rounding up) = fractional part of rate
	int nAgg = (int)Progen::aggrecanSynthRate;
	if ((float)rand_r(seed) / RAND_MAX < Progen::aggrecanSynthRate - nAgg) nAgg++;

#ifdef MODEL_SCAFFOLD
	if (Agent::agentPatchPtr[in].type[read_t] == CaAlg) {
		// progen on scaffold only loops aggrecan, never collagen
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
	else {
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
#else
	for (int i = 0; i < nAgg; i++)
		this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
#endif
}

void Progen::create_cytokines(float patchTGF, float patchIL1beta, float patchTNF) {
	int in = this->index[read_t];
	// Change in chemicals due to cells:
#ifdef CALIBRATION
	this->addPatchChemSecretion(TGF, in, Progen::cytokineSynthesis[Progen::CYTOKINE_TGF_BASELINE] + Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TGF] * (patchTGF)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_IL1BETA] * (patchIL1beta)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TNF] * (patchTNF));//this->addPatchChemSecretion(TGF, in,  Chondrocyte::cytokineSynthesis[0] + Chondrocyte::cytokineSynthesis[1]*(1 + Chondrocyte::cytokineSynthesis[2]*patchTNF);
	//this->addPatchChemSecretion(TGF, in, 0; //DEBUG : constant TGF
	this->addPatchChemSecretion(TNF, in, Progen::cytokineSynthesis[Progen::CYTOKINE_TNF_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_IL1BETA] * ((patchIL1beta) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(TNF, in, Chondrocyte::cytokineSynthesis[3] + Chondrocyte::cytokineSynthesis[4]/(1 + patchTGF*Chondrocyte::cytokineSynthesis[5]);
	//this->addPatchChemSecretion(TNF, in, 0; //DEBUG : constant TNF
	this->addPatchChemSecretion(IL1beta, in, Progen::cytokineSynthesis[Progen::CYTOKINE_IL1BETA_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TNF] * ((patchTNF) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(IL1beta, in, Chondrocyte::cytokineSynthesis[6] + (Chondrocyte::cytokineSynthesis[7]*patchTNF)/(Chondrocyte::cytokineSynthesis[8] + Chondrocyte::cytokineSynthesis[9]*patchTGF);
#else
	this->addPatchChemSecretion(TGF, in, 1 + (0.25 * patchTGF + 1.3 * patchIL1beta + 5.11 * patchTNF));//9.98 + 2.58*patchTGF + 5.11*patchTNF;				//2.11 + 3.7*patchTGF;
	this->addPatchChemSecretion(TNF, in, 2.58 + (2.42 * patchIL1beta) / (1 + 4.22 * patchTGF));//5.16 + (2.42*patchIL1beta)/(1 + 4.22*patchTGF);	//2.4*patchIL1beta + 4.8/(1 + 1.27*patchTGF);		
	this->addPatchChemSecretion(IL1beta, in, 0 + (5.43 * patchTNF) / (1 + 3.26 * patchTGF));//2.11 + (5.43*patchTNF)/(1 + 3.26*patchTGF);		//4;
#endif
}

float Progen::get_migration_speed() {
#ifdef CALIBRATION
	float migration_ummin = BMWorld::migrationMult * (Progen::CaAlgMigration[Progen::MIGRATION_ELASTICITY_EFFECT] * log(BMWorld::E) + Progen::CaAlgMigration[Progen::MIGRATION_BASELINE_SPEED]); // um/min
#else
	float migration_ummin = 0.1096 * log(BMWorld::E) + ((NP::migrationSpeed - Stem::migrationSpeed) / 2); // um/min //float migration_ummin =  0.1213*log10(Agent::agentWorldPtr->E) + 0.223; // um/min
#endif
	migration_ummin = std::max(0.0f, migration_ummin); // no negative speeds
	Progen::migrationSpeed = migration_ummin * 30 / (Agent::agentWorldPtr->patchlength * 1000);
	//cout << "        Progenitor cell migration Speed (patch/tick) = " << stochasticRound(Progen::migrationSpeed) << endl;
	return stochasticRound(Progen::migrationSpeed);
}

float Progen::get_apoptosis_chance() {
	return Progen::apoptosisChance;
}

float Progen::get_OCR() {
	return Progen::OCR / 2; // convert fmol/cell/h to fmol/cell/tick
}

/* -------------------------------------------------------------------------- */
/*                                     NP                                     */
/* -------------------------------------------------------------------------- */
int NP::get_max_doublings() { return 27; }

float NP::get_prolif_prob(float meanTGF,
	float meanIL1,
	float meanTNF) {

	int TGFrelated = 0;

#ifdef CALIBRATION
	if (meanTGF <= Cell::proliferation[Cell::PROLIFERATION_TGF_THRESHOLD]) {
#else
	if (meanTGF <= 10) {
#endif
		TGFrelated = 1;  // Low TGF (0.1-1 ng) stimulate chond proliferation and attraction.
	}
	else {
		TGFrelated = -1;  // High TGF (1-10 ng) inhibits proliferation.
	}

#ifdef CALIBRATION
	float prolif = Cell::proliferation[Cell::PROLIFERATION_LOG_SCALE] * (log10(1 + meanTNF + meanIL1 + TGFrelated * meanTGF)) + Cell::proliferation[Cell::PROLIFERATION_LOG_OFFSET];
#else  
	float prolif = log10(1 + meanTNF + meanIL1 + TGFrelated * meanTGF);
#endif 

	return prolif;
}

void NP::calculate_ecm_synth_rates(float meanTGF, float meanIL1, float meanTNF, float patchesVolume) {
#ifdef CALIBRATION
	// rates are in pg/cell/day, converted to pg/cell/tick (divided by 48.0 ticks per day at the end of this eq)
	NP::collagenSynthRate = NP::CollagenSynth[NP::COLLAGEN_SCALING_FACTOR]
		* (NP::CollagenSynth[NP::COLLAGEN_TIME_EFFECT] * BMWorld::reportDay() + NP::CollagenSynth[NP::COLLAGEN_BASELINE_RATE]) / 48.0;
	NP::aggrecanSynthRate = NP::AggrecanSynth[NP::AGGRECAN_SCALING_FACTOR]
		* (NP::AggrecanSynth[NP::AGGRECAN_TIME_EFFECT] * BMWorld::reportDay() + NP::AggrecanSynth[NP::AGGRECAN_BASELINE_RATE]) / 48.0;
#else
	// constant rates from the slopes of accumulated ECM in IVD cells in alginate
	// (collagen 6.45 ug/mL/day at 2x10^6 cells/mL; GAG 38 ug/10^6 cells/day), in pg/cell/day
	NP::collagenSynthRate = 3.2 / 48.0;
	NP::aggrecanSynthRate = 38.0 / 48.0;
#endif
}

void NP::create_ecm(float meanTGF, float meanIL1, float meanTNF) {

	int in = this->index[read_t];
	int tid = 0;

#ifdef _OMP
	tid = omp_get_thread_num();
#endif
	unsigned int* seed = &(agentWorldPtr->seeds[tid]);

	// Round each rate up or down; P(rounding up) = fractional part of rate
	int nCol = (int)NP::collagenSynthRate;
	if ((float)rand_r(seed) / RAND_MAX < NP::collagenSynthRate - nCol) nCol++;
	int nAgg = (int)NP::aggrecanSynthRate;
	if ((float)rand_r(seed) / RAND_MAX < NP::aggrecanSynthRate - nAgg) nAgg++;

#ifdef MODEL_SCAFFOLD
	if (Agent::agentPatchPtr[in].type[read_t] == CaAlg) {
		// loops based on synth rates calculated in calculate_ecm_synth_rates()
		for (int i = 0; i < nCol; i++)
			this->makeOCollagen(meanTGF, meanIL1);
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
	else {
		for (int i = 0; i < nCol; i++)
			this->makeOCollagen(meanTGF, meanIL1);
		for (int i = 0; i < nAgg; i++)
			this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
	}
#else
	for (int i = 0; i < nCol; i++)
		this->makeOCollagen(meanTGF, meanIL1);
	for (int i = 0; i < nAgg; i++)
		this->makeOAggrecan(meanTNF, meanTGF, meanIL1);
#endif
}

void NP::create_cytokines(float patchTGF, float patchIL1beta, float patchTNF) {
	int in = this->index[read_t];
	// Change in chemicals due to cells:
#ifdef CALIBRATION
	this->addPatchChemSecretion(TGF, in, Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_BASELINE] + Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TGF] * (patchTGF)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_IL1BETA] * (patchIL1beta)+Cell::cytokineSynthesis[Cell::CYTOKINE_TGF_FEEDBACK_TNF] * (patchTNF));//this->addPatchChemSecretion(TGF, in,  Chondrocyte::cytokineSynthesis[0] + Chondrocyte::cytokineSynthesis[1]*(1 + Chondrocyte::cytokineSynthesis[2]*patchTNF);
	//this->addPatchChemSecretion(TGF, in, 0; //DEBUG : constant TGF
	this->addPatchChemSecretion(TNF, in, Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_IL1BETA] * ((patchIL1beta) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_TNF_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(TNF, in, Chondrocyte::cytokineSynthesis[3] + Chondrocyte::cytokineSynthesis[4]/(1 + patchTGF*Chondrocyte::cytokineSynthesis[5]);
	//this->addPatchChemSecretion(TNF, in, 0; //DEBUG : constant TNF
	this->addPatchChemSecretion(IL1beta, in, Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_BASELINE] + (Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TNF] * ((patchTNF) / (1 + Cell::cytokineSynthesis[Cell::CYTOKINE_IL1BETA_FEEDBACK_TGF_DENOM] * patchTGF))));//this->addPatchChemSecretion(IL1beta, in, Chondrocyte::cytokineSynthesis[6] + (Chondrocyte::cytokineSynthesis[7]*patchTNF)/(Chondrocyte::cytokineSynthesis[8] + Chondrocyte::cytokineSynthesis[9]*patchTGF);
#else
	this->addPatchChemSecretion(TGF, in, 10 + 0.05 * (patchTGF + 10 * patchTNF));//9.98 + 2.58*patchTGF + 5.11*patchTNF;				//2.11 + 3.7*patchTGF;
	this->addPatchChemSecretion(TNF, in, 5 + (2.4 * patchIL1beta) / (1 + 4 * patchTGF));//5.16 + (2.42*patchIL1beta)/(1 + 4.22*patchTGF);	//2.4*patchIL1beta + 4.8/(1 + 1.27*patchTGF);		
	this->addPatchChemSecretion(IL1beta, in, 2 + (5 * patchTNF) / (1 + 3.2 * patchTGF));//2.11 + (5.43*patchTNF)/(1 + 3.26*patchTGF);		//4;
#endif
}

float NP::get_migration_speed() {
#ifdef CALIBRATION
	float migration_ummin = BMWorld::migrationMult * (NP::CaAlgMigration[NP::MIGRATION_ELASTICITY_EFFECT] * log(BMWorld::E) + NP::CaAlgMigration[NP::MIGRATION_BASELINE_SPEED]); // um/min
#else
	float migration_ummin = 0.1096 * log(BMWorld::E) + 0.2431; // um/min //float migration_ummin =  0.1213*log10(Agent::agentWorldPtr->E) + 0.223; // um/min
#endif
	migration_ummin = std::max(0.0f, migration_ummin); // no negative speeds
	// um/min -> patches/tick (patchlength in mm; 30 min per tick)
	NP::migrationSpeed = migration_ummin * 30 / (Agent::agentWorldPtr->patchlength * 1000);
	//cout << "        NP cell migration Speed (patch/tick) = " << stochasticRound(NP::migrationSpeed) << endl;
	return stochasticRound(NP::migrationSpeed);
}

bool NP::can_tgf_excite() {
	return this->meanNeighborConcentration(TGF) > 0;
}

float NP::get_apoptosis_chance() {
	return NP::apoptosisChance;
}

float NP::get_OCR() {
	return NP::OCR / 2; // convert fmol/cell/h to fmol/cell/tick
}
