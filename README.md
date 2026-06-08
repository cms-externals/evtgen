# EvtGen README

## Introduction

EvtGen is a simulation generator in particle physics, specialised in simulating the decays of heavy particles containing beauty or charm quarks.
The package is open source and written in C++.
Since its initial development in the 1990s at the CLEO and BaBar collaborations,
EvtGen has cemented itself as an indispensable tool for heavy-flavour physics and is now used by all major particle collider experiments worldwide,
including LHCb, ATLAS, CMS and ALICE at CERN, as well as Belle/Belle II and BESIII.

EvtGen has incorporated more than 130 decay models to simulate the kinematics of various decay modes.
It contains interfaces to Pythia8 for fragmentation of generic quark combinations and to TAUOLA for decays of $`\tau`$ leptons.
Final-state radiation is simulated with external plugins (after burners).
Available options are PHOTOS, Sherpa's PHOTONS++ and VinciaQED (inside Pythia8).

EvtGen maintains a decay table with known branching fractions of decays and model configurations.
For cases where branching fractions do not add up to unity, Pythia8 fragmentation is used to fill up the remaining decays.
The decay table from the Belle II experiment has been recently included as an alternative.
EvtGen also maintains a table of particle properties in a particle definition list (PDL).

## :hammer_and_wrench: Building the code

To simplify the procedure you can use the setupEvtGen.sh script, which
automates the process of downloading and building EvtGen and all dependencies
from source. There are variables in the script that can be edited to set the
installation location and the versions of EvtGen and each dependency (for more
details see below) to be used.

Alternatively you can perform a manual build, for example if you are building
against an existing installation of the dependencies, e.g. LCG releases.
This procedure is described in the rest of this section.

To build the EvtGen code, first make sure that there is a valid (C++) version
of HepMC avilable:

HepMC    http://hepmc.web.cern.ch/hepmc/

HepMC is used to store particle information.
We now recommend using HepMC3 but support for HepMC2 continues to be available.

Optionally, it is possible to use other external generators, such as Pythia8
(for Pythia decays in the DECAY.DEC file, for example), PHOTOS, Sherpa's Photons++
or Vincia (for radiative corrections) and Tauola (for tau decays):

Pythia8  https://pythia.org/

PHOTOS   https://photospp.web.cern.ch/

Tauola   https://tauolapp.web.cern.ch/

Sherpa   https://sherpa-team.gitlab.io/

All of these packages have instructions for building them.

For HepMC3 support the following versions are required:
* Pythia8: 8.201 or newer
* PHOTOS: 3.64 or newer
* Tauola: 1.1.8 or newer
* Sherpa: 2.0.0 or newer

Once these packages are available, build the EvtGen release by creating a build directory
(assumed in the following to be called `build_dir`) alongside the EvtGen source directory (assumed in the following to be called `evtgen.git`) and running:
```
cmake -S evtgen.git -B build_dir <options>
```
using the following options:

  `-DCMAKE_INSTALL_PREFIX=<location>` : Location in which to install EvtGen (highly recommended)

  `-DEVTGEN_HEPMC3=ON`                : Enable HepMC3 support (default)
                                        To use HepMC2, set this to OFF instead.

  `-DHEPMC3_ROOT_DIR=<location>`      : Location of HepMC3 install directory
                                        While linking with either HepMC2 or HepMC3 is mandatory,
                                        depending on your environment the installation may be
                                        detected automatically.  Failing this, you can specify
                                        the location via this option.

  `-DHEPMC2_ROOT_DIR=<location>`      : Location of HepMC2 install directory
                                        While linking with either HepMC2 or HepMC3 is mandatory,
                                        depending on your environment the installation may be
                                        detected automatically.  Failing this, you can specify
                                        the location via this option.

  `-DEVTGEN_PYTHIA=ON`                : Enable linking with Pythia 8 (OFF by default)

  `-DPYTHIA8_ROOT_DIR=<location>`     : Location of Pythia8 install directory
                                        As with HepMC this may be automatically detected
                                        depending on your build environment, otherwise the
                                        location can be specified via this option.

  `-DEVTGEN_PHOTOS=ON`                : Enable linking with PHOTOS++ (OFF by default)

  `-DPhotos++_ROOT_DIR=<location>`
  or
  `-DPHOTOSPP_ROOT_DIR=<location>`    : Location of PHOTOS++ install directory
                                        As with HepMC this may be automatically detected
                                        depending on your build environment, otherwise the
                                        location can be specified via this option.

  `-DEVTGEN_TAUOLA=ON`                : Enable linking with Tauola++ (OFF by default)

  `-DTauola++_ROOT_DIR=<location>`
  or
  `-DTAUOLAPP_ROOT_DIR=<location>`    : Location of Tauola++ install directory
                                        As with HepMC this may be automatically detected
                                        depending on your build environment, otherwise the
                                        location can be specified via this option.

  `-DEVTGEN_SHERPA=ON`                : Enable linking with Sherpa (OFF by default)

  `-DEVTGEN_SHERPA3=ON`               : Enable linking with Sherpa 3 (ON by default),
                                        otherwise Sherpa 2.

  `-DSHERPA_ROOT_DIR=<location>`      : Location of Sherpa install directory
                                        As with HepMC this may be automatically detected
                                        depending on your build environment, otherwise the
                                        location can be specified via this option.

  `-DEVTGEN_BUILD_DOC=ON`             : Enable building documentation in 'doc' directory (OFF by default)

  `-DEVTGEN_BUILD_TESTS=ON`           : Enable building executables in 'test' directory (OFF by default)

  `-DEVTGEN_BUILD_VALIDATIONS=ON`     : Enable building executables in 'validation' directory (OFF by default)

Then compile and (optionally, although highly recommended) install the EvtGen code using

```
cmake --build build_dir
cmake --install build_dir
```

This should create the libraries `libEvtGen.so` and `libEvtGenExternal.so`, as well as the archives
`libEvtGen.a` and `libEvtGenExternal.a` (the "EvtGenExternal" library/archive will not be created
if linking is not enabled for any of the external generators).

A series of validation and test executables are also created (discussed below).
The CMakeLists.txt file in these two directories can be used as a template for building any
user executables.

The build/install will also create CMake config files that allow the library targets to be
easily imported into other projects.

To use Pythia 8, the environment variable PYTHIA8DATA needs to be set to the location
of the corresponding xml documentation directory, which also contains the default values
for particle decays and models: `<location of Pythia 8 base directory>/xmldoc`

## :gear: Use of EvtGen with multithreading

To use EvtGen in a multithreaded application (possible since release 3.0.0), you need to create one EvtGen object instance per thread and it needs to remain local to that thread.

For example this can be achieved as follows:
```C++
#include "EvtGen/EvtGen.hh"

#include "EvtGenBase/EvtAbsRadCorr.hh"
#include "EvtGenBase/EvtExternalGenList.hh"

// Include your specific random engine, e.g., EvtMTRandomEngine
#include "EvtGenBase/EvtMTRandomEngine.hh"

class EvtGenInterface {
  public:
    EvtGenInterface( const std::string& decayFile,
                     const std::string& userDecayFile,
                     const std::string& pdlFile ) :
        m_decFile{ decayFile },
        m_userDecFile{ userDecayFile },
        m_pdlFile{ pdlFile }
    {
    }

    void process( EvtParticle* parent )
    {
        // Lazy initialisation: Create the engine if it doesn't exist for this thread
        if ( !s_evtGen ) {
            setupThread();
        }
        s_evtGen->generateDecay( parent );
    }

  private:
    void setupThread()
    {
        // Setup Random Engine
        // Create the thread-local random engine
        s_randomEngine = std::make_unique<EvtMTRandomEngine>();

        // Setup External Models (PHOTOS, Pythia, etc.)
        // Note: These must remain in scope or be owned by the thread-local storage

        // Add external generator models: Pythia8, PHOTOS++ and Tauola++
        const bool convertPythiaCodes( false );
        // Use the EvtGen random generator
        const bool useEvtGenRandom( true );
        // Pythia8 xml directory: use empty string here => sets it via PYTHIA8DATA
        const std::string xmlDir( "" );
        // Photon type for PHOTOS++
        const std::string photonType( "gamma" );

        // Define external generators via factory method
        EvtExternalGenList genList( convertPythiaCodes, xmlDir, photonType,
                                    useEvtGenRandom );

        // Radiative correction engine (PHOTOS++ is default)
        // Managed internally/globally
        EvtAbsRadCorr* fsrEngine = genList.getPhotosModel();

        // Pythia8 and Tauola++ models
        std::list<EvtDecayBase*> extraModels = genList.getListOfModels();

        // Create EvtGen engine from decay file, evt.pdl file and random engine
        const int mixingType( 1 );
        const bool useXml( false );

        s_evtGen = std::make_unique<EvtGen>(
            m_decFile.c_str(), m_pdlFile.c_str(), s_randomEngine.get(),
            fsrEngine, &extraModels, mixingType, useXml );

        // Read the optional signal decay file
        if ( !m_userDecFile.empty() ) {
            s_evtGen->readUDecay( m_userDecFile.c_str() );
        }
    }

    // Thread-local members: One instance per thread (use `s_` prefix)
    static thread_local std::unique_ptr<EvtGen> s_evtGen;
    static thread_local std::unique_ptr<EvtRandomEngine> s_randomEngine;

    // Shared configuration
    std::string m_decFile;
    std::string m_userDecFile;
    std::string m_pdlFile;
};

// Definitions of static thread_local members (marked with `s_` prefix)
thread_local std::unique_ptr<EvtGen> EvtGenInterface::s_evtGen = nullptr;
thread_local std::unique_ptr<EvtRandomEngine> EvtGenInterface::s_randomEngine = nullptr;
```

## :hammer_and_wrench: External Generator Integration (Release 3)

### Sherpa 3.0+ Environment Configuration
When using **Sherpa 3.0.0 or later**, the generator uses a modular plugin architecture. If you are using Sherpa via **CVMFS** or a non-standard installation path, the dynamic loader may fail to find physics modules (e.g., `libSherpaSM.so`), resulting in a crash during initialisation.

**Note:** This configuration is required for Sherpa 3.0.0+ and is NOT necessary for legacy Sherpa versions (e.g., **2.2.15**).

To ensure Sherpa can load its internal modules at runtime, you must include the specific `SHERPA-MC` library subdirectory in your `LD_LIBRARY_PATH`:

```bash
# Example for LCG 107 on x86_64-el9
export SHERPA_ROOT=/cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-clang16-opt
export SHERPA_LIBRARY_PATH=${SHERPA_ROOT}/lib64/SHERPA-MC
export LD_LIBRARY_PATH=${SHERPA_LIBRARY_PATH}:${LD_LIBRARY_PATH}
```

If you are not on CVMFS, you can generally find the required path by running `sherpa-config --libdir` and appending `/SHERPA-MC`.

## :high_brightness: Final-State Radiation (FSR)

In EvtGen release 3, the legacy `PHOTOS` flag and implicit initialisation have been replaced by a flexible FSR Engine interface.
Users must explicitly instantiate an FSR engine and pass it to the EvtGen constructor.

### C++ API Setup

Use `EvtExternalGenList` to retrieve the desired FSR model (PHOTOS, Sherpa, or Vincia).
This example is an excerpt from [`test/testDecayModel.cc`](./test/testDecayModel.cc).

```C++
// Setup the External Generator List
bool convertPythiaCodes = false;
EvtExternalGenList genList(convertPythiaCodes, "", "gamma", true, true);

// Select the FSR Engine
EvtAbsRadCorr* radCorrEngine = nullptr;

// Options include:
switch (myConfig.fsrType) {
    case PHOTOS:
        radCorrEngine = genList.getPhotosModel();
        break;
    case SHERPA:
        // params: cutoff, mode, use_me
        radCorrEngine = genList.getSherpaPhotonsModel(1e-7, 1, 0);
        break;
    case VINCIA:
        radCorrEngine = genList.getVinciaQEDModel(1.0e-7);
        break;
}

// Pass the engine to the main EvtGen object
static thread_local EvtGen theGen{"DECAY.DEC", "evt.pdl",
                                 randomEngine, radCorrEngine};
```

> [!WARNING] Sherpa Cleanup
> If your build includes **Sherpa**, you must manually trigger the cleanup of its static global instances
> to avoid a **segmentation fault** during program termination.
>
> Add the following block to the end of your `main()` function (after the event loop):
>
> ```C++
> #ifdef EVTGEN_SHERPA
>     // Explicitly destroy Sherpa/PHOTONS++ static instances.
>     // This prevents a SegFault caused by the C++ static destruction order.
>     EvtSherpaPhotons::finalise();
> #endif
> ```


### Configuration

EvtGen provides flexibility to steer internal parameters for different FSR (QED radiation) generator engines. Default values are managed in [`EvtExternalGenList.hh`](./EvtGenExternal/EvtExternalGenList.hh)

#### 1. PHOTOS Interface

The PHOTOS engine handles QED radiative corrections. The interface allows tuning of the infrared limit and interference weights.

```C++
EvtAbsRadCorr* getPhotosModel(const double infraredCutOff = 1.0e-7,
                             const double maxWtInterference = 64.0);

```

| Parameter | Default | Description |
| --- | --- | --- |
| `infraredCutOff` | `1.0e-7` | Photon energy cut-off (in GeV). |
| `maxWtInterference` | `64.0` | Maximum value for the interference weight. |

* **Reference:** [Comput.Phys.Commun. 199 (2016) 86-101](https://doi.org/10.1016/j.cpc.2015.09.013)

#### 2. Sherpa (Photons++) Interface

The Sherpa interface supports both soft-photon approximations and exact matrix-element corrections.

```C++
EvtAbsRadCorr* getSherpaPhotonsModel(const double infraredCutOff = 1.0e-7,
                                    const int mode = 2,
                                    const int useME = 0);

```

| Parameter | Default | Description |
| --- | --- | --- |
| `infraredCutOff` | `1.0e-7` | Photon energy cut-off (in GeV). |
| `mode` | `2` | Switches ON hard emission corrections. For soft-photon approach use `1`. |
| `useME` | `0` | Switches exact matrix-element corrections `ON (1)` or `OFF (0)`. *Note: Only applicable when* `mode = 2`. |

* **Reference:** See the [Sherpa 2](https://sherpa-team.gitlab.io/sherpa/v2.2.16/index.html#QED-Corrections) and [Sherpa 3](https://sherpa-team.gitlab.io/sherpa/v3.0.4/manual/parameters/qed-corrections.html) manuals.

#### 3. Vincia QED Interface

The Vincia antenna shower model uses a transverse-momentum-based cut-off.

```C++
EvtAbsRadCorr* getVinciaQEDModel(const double infraredCutOff = 1.0e-7);

```

| Parameter | Default | Description |
| --- | --- | --- |
| `infraredCutOff` | `1.0e-7` | Photon **transverse momentum** ($p_T$) cut-off (in GeV) relative to the radiation dipole axis. |

* **Reference:** Vincia publication in preparation.

### Decay Card Usage

Once the engine is initialised in your executable, FSR can be toggled in the .dec file.
The legacy PHOTOS keyword is deprecated in favor of the FSR flag.

#### Option A: Global FSR

Enable FSR for all applicable decays by adding this at the top of the decay card:
`yesFSR;`

FSR can also be disabled globally using `noFSR` instead.

#### Option B: Per-Channel FSR

Add the FSR flag to a specific decay channel:

```
Decay Upsilon(4S)
0.000015583 e+      e-      FSR  VLL;
Enddecay
```

## :test_tube: Validation and Model Testing

EvtGen Release 3 includes a standardised testing utility, [`test/testDecayModel.hh`](./test/testDecayModel.hh),
allowing users to interactively experiment with decay models, validate new implementations, and study FSR effects without writing custom standalone code.

### The testDecayModel Utility
This module instantiates the `EvtGen` object and executes simulations based on JSON configuration files.
It automatically fills histograms for physical observables (masses, momenta, angles) defined within the testing suite.

**Location:** After installation, the executable and configuration samples are located in `share/EvtGen/test/` under the install prefix.

**Execution:**
To run a test, provide a physics configuration JSON and a global configuration JSON:
```bash
./testDecayModel jsonFiles/PHSP__Bu_Kpi0_yesFSR.json jsonFiles/config/default.json
```

### 2. Configuration via JSON

The testing suite supports decay chains up to three generations: `parent`, `daughters`, and `grand_daughters`.

#### Physics Configuration

Users can define the decay mode and model parameters directly.
For example, to test a specific $`B \to K \pi^0`$ phase space decay with FSR, the JSON specifies the PDG IDs and the model name (`PHSP`).

#### Global Configuration (`default.json`)

You can modify execution behavior in the global config to utilise multi-threading (`StdLib` or `TBB` models) or switch FSR engines:

```json
{
    "threads" : 4,
    "thread_model" : "StdLib",
}
```

### 3. Advanced FSR Options

To activate the FSR simulation, you must add the `"yesFSR"` argument to your config file.

```json
{
    "fsr_generator" : "PHOTOS",
    "extras" : ["yesFSR"],
}
```

While `PHOTOS` is the default legacy generator option,
the `fsr_generator` option allows users to leverage Sherpa or Vincia for QED radiation.

**Sherpa Photons Modes:**
The `SherpaPhotons` engine supports different levels of precision:

* `SherpaPhotons1`: Soft-photon (YFS) approach.
* `SherpaPhotons20`: Soft-photon approach with hard emission corrections.
* `SherpaPhotons21`: Soft-photon approach with exact matrix-element corrections.

The `SherpaPhotons20` option makes a good compromise between speed and precision, with
results generally in good agreement with `PHOTOS`. It can be set up in the configuration as shown below.

```json
{
    "fsr_generator" : "SherpaPhotons20"
}

```

**Vincia QED:**

* `VinciaQED`: Antenna-based QED shower integrated with the Pythia8/Vincia framework.

It can be set up in the configuration as shown below.

```json
{
    "fsr_generator" : "VinciaQED"
}

```

### Developing New Models

For developers, [`testDecayModel`](./README.md#test_tube-validation-and-model-testing) is the recommended environment for model validation.
New tests will be required for new model additions.

To add a new test:

1. Define necessary variables/observables in `createCalculators` in [`test/variableFactory.cc`](./test/variableFactory.cc)
and document them in [`test/variableFactory.hh`](./test/variableFactory.hh) (if not already present).
2. Create a new JSON file in [`jsonFiles/`](./test/jsonFiles) describing your decay chain and model parameters.
3. Compare the resulting histograms against theoretical expectations or legacy versions.

## :test_tube: Multiple Decay Tables (Experimental Feature)

Since Release 3, EvtGen supports loading multiple decay tables simultaneously.
This feature is designed for **systematic studies**, allowing you to calculate event weights based on alternative branching fraction (BF) scenarios
without re-running full simulations.

### 1. How it works

* **Nominal Table:** The first table in the list (index 0) is used for the actual simulation.
* **Alternative Tables:** Subsequent tables (index 1, 2, ...) are used to calculate weights.
* **The Weight:** For each decay node, a weight is calculated as $`w = \frac{{\cal B}({\rm alternative})}{{\cal B}({\rm nominal})}`$. The total event weight is the product of these ratios across the decay chain.

> [!IMPORTANT] Current limitation
> Only Branching Fractions are reweighted. Differences in decay models or model parameters between tables are ignored.

### 2. Implementation in C++

To use this feature, pass a `std::vector` of table paths to the `EvtGen` constructor:

```C++
std::vector<std::string> decayTables{ "../DECAY.DEC", "../DECAY_ALT_TEST.DEC" };

static thread_local EvtGen theGen{ decayTables, "../evt.pdl",
                                   randomEngine, radCorrEngine };

```

EvtGen includes a dummy test table `../DECAY_ALT_TEST.DEC` with some minor (non-physical)
modifications of the branching fractions in the default `../DECAY.DEC` table.

### Table Preparation & Constraints

Alternative tables must be "compatible" with the nominal table:

* **Aliases:** Do **not** repeat Alias definitions in alternative tables. Aliases should only be defined in the nominal table to avoid initialisation crashes.
* **Consistency:** If a decay exists in the nominal table but is missing in the alternative table, the weight for that branch will effectively become zero.
* **Utilities:** A script to prepare and "clean" alternative tables is in preparation.

#### Retrieving Weights

You can calculate the weight for a specific decay chain recursively.
You may also provide a **filter function** to only include specific particles (e.g., only B-hadrons) in the reweighting logic:

```C++
// Example: Get reweighting factor for the 1st alternative table (index 1)
// filterFunction: optional function to select specific particles to reweight
const double eventWeight = (tableIndex == 0) ? 1.0 :
                           parent->getDecayChainWeight(tableIndex, filterFunction);

```

### 3. Usage with the Validation Tool (`testDecayModel`)

You can validate reweighting logic using the JSON configuration in the testing framework.
An example of how to test multiple alternative decay tables is provided in
the test [`VSS__Upsilon4S_BdBdbar_altTable.json`](./test/jsonFiles/VSS__Upsilon4S_BdBdbar_altTable.json).
The tables (and the evt.pdl) file can be set up as shown below.

```json
{
    "decay_tables" : ["../DECAY.DEC", "../DECAY_ALT_TEST.DEC"],
    "table_index" : 2,
    "evt_pdl" : "../evt.pdl",
    "filter_function" : "containsBeautyHadron",
}
```

| Variable | Description |
| --- | --- |
| `decayWeight` | The ratio $`{\cal B}({\rm alternative})/{\cal B}({\rm nominal})`$ for a single particle's decay. |
| `decayChainWeight` | The product of ratios for the entire tree (starting from the particle). |

## Legacy code validation

The [`validation`](./validation) sub-directory contains legacy code validation test cases for Pythia, Tauola
and B mixing models.

Note that these executables also depend on ROOT, which is only used to create ntuples and
plots for the validation examples.

The script `genAllDecayExamples.sh` runs other scripts that generate a range of decay
modes using the `genExampleRootFiles.cc` program. The script compareAllDecays.sh runs
a range of scripts that creates comparison plots using the `compareRootFiles.cc` program.
For now, the comparisons use the same plots, but each of the "compare.sh" files can
be edited to compare any two versions of ROOT data created by the
`genExampleRootFiles.cc` program.

The `testCPVDecays.cc` program runs a test for the B mixing decay model.

## Examples

Some examples are provided in the test sub-directory.

Note that these executables also depend on ROOT, which is only used to create ntuples and
plots for the validation examples.

Running the script `./do_tests` will run a series of EvtGen examples.
Example decay files are in the test/exampleFiles sub-directory.

## Release notes

See [`History.md`](./History.md) for a detailed list of changes to this package.

Other major points comparing changes between release
[`R01-01-00`](https://gitlab.cern.ch/evtgen/evtgen/-/tree/R01-01-00)
and the 2009 release are the following:

1. This version requires HepMC (version 2.04 and above) for storing event structures
   of particle decays, and can also use Pythia 8 (version 8.180 and above is required)
   and the C++ interfaced packages PHOTOS (version 3.5.2 and above) and Tauola
   (version 1.0.7 and above). These external generators are included via engine
   classes in the new sub-directory `EvtGenExternal`.

   Two libraries can be created for EvtGen:
   i) `libEvtGen.so` contains the `EvtGenBase` and `EvtGenModel` core code/decay models,
   ii) `libEvtGenExternal.so` contains _only_ the code within `EvtGenExternal`.
   This means that the external generator interface can be ignored by not
   loading/creating the 2nd library `libEvtGenExternal.so`.

   In the installation instructions below, it is possible to select which external
   generators you want to use. Note, however, that the generic "DECAY.DEC" file
   contains Pythia decays, and if Pythia is not included in the build, these
   decays are not generated (in fact, they would need a new decay model specified).
   Likewise, if PHOTOS is not included, there will be no radiative corrections
   done for particle decays.

   To use the external generators, use the following code:
   ```C++
   #include "EvtGenBase/EvtAbsRadCorr.hh"
   #include "EvtGenBase/EvtDecayBase.hh"

   #include "EvtGenExternal/EvtExternalGenList.hh"

   // Set up the default external generator list: PHOTOS, Pythia and/or Tauola
   EvtExternalGenList genList;
   EvtAbsRadCorr* radCorrEngine = genList.getPhotosModel();
   std::list<EvtDecayBase*> extraModels = genList.getListOfModels();

   // Create the EvtGen generator object
   EvtGen myGenerator( "decayFile.dec", "evt.pdl", randomEnginePointer,
                       radCorrEngine, &extraModels );

   //If you don't want to use external generators, use the following:
   //EvtGen myGenerator("decayFile.dec", "evt.pdl", randomEnginePointer);
   ```

   To use Sherpa's PHOTONS++ generator instead of PHOTOS, replace above `getPhotosModel()` with `getSherpaPhotonsModel()`.

   The files [Pythia8_README.md](Pythia8_README.md) and [Tauola_README.md](Tauola_README.md) have more details about
   using the new Pythia 8 and Tauola generators (called via the PYTHIA and TAUOLA
   "decay.dec" model names). The legacy PHOTOS++ generator is still called via the PHOTOS
   "decay.dec" model name.

   It is now possible to use alias particle decays for the Pythia 8 model.
   Two Pythia 8 instances are used in `EvtPythiaEngine` for normal and aliased decays.
   Since the underlying code for PHOTOS and Tauola is still Fortran, it is only
   possible to have one unique instance of each of these external generators.
   This can only be fixed if these packages are converted to pure C++ code.


2. This version of EvtGen is effectively a merger of the latest LHCb and BaBar
   `EvtGenBase` and `EvtGenModels` code. Various decay models have been added, and
   there have been a range of bug fixes.


3. There is also a new Dalitz decay class model `GENERIC_DALITZ`
   (`EvtGenModels/EvtGenericDalitz.cpp`), that should be used instead of `EvtDDalitz`.
   The generic Dalitz model uses xml files to configure the resonance amplitude
   parameters (instead of being hardcoded in `EvtDDalitz`):
   ```
   Decay D+
   1.0  K-  pi+  pi+  GENERIC_DALITZ MyDalitzParameters.xml;
   Enddecay
   ```

   Examples of xml Dalitz parameter files are given in the sub-directory
   validation/DalitzFiles, e.g. see DalitzDecays.xml.


4. It is possible to use decay files in xml format. Use the python script
   scripts/convertDecayFile.py for converting decay files to the new format.
   The `src/EvtGen.cpp` constructor has an additional boolean argument useXml that
   needs to be set to true if xml decay files are to be used (default is useXml=false).
   For example, `DECAY_2010.XML` is the xml version of `DECAY_2010.DEC`.


5. Bug fixes for Bs mixing decay/CP violation amplitudes.
   Added the capability to use either coherent or incoherent mixing in `EvtCPUtil`.
   One or the other can be chosen as the mixing method for the B system by
   choosing 0 (coherent) or 1 (incoherent) for the last integer argument
   in the `EvtGen()` constructor.
