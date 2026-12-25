/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// main.cpp: source for executable
// 
// Compile with make and execute with ./calodisplay -h to see available options
//
/******************************************************************************/

#include "EventDisplay.h"
#include "Globals.h"
#include "PathUtils.h"

#include <csignal>
#include <cstring>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>
#include <TError.h>
#include <TRint.h>

using namespace std;

// (if empty, chosen from the name of the geometry file, see defaultConfigFile)
std::string configFile = "";

// the default configuration for a geometry file: config_o2.json for the
// ALLEGRO o2 models (with the straw tube tracker), config_o1.json otherwise
// (with the drift chamber)
std::string defaultConfigFile(const std::string &geomFile)
{
  return std::filesystem::path(geomFile).filename().string().find("_o2_") != std::string::npos ? "config_o2.json"
                                                                                               : "config_o1.json";
}

std::string usage(bool verbose = false)
{
  EventDisplay aDisplay;
  std::string use = "Usage:\n\n";
  use += "calodisplay [-h] [--nocache] [--debug] [-g|--geometry <geomFile.gdml|root>] [--constants <constants.json>] [--writeconstants <constants.json>] [-e|--events <eventFile.root>] [-c|--config <configFile.json>] [--set <key>=<value>] [-s|--skipEvents <nevents>]\n";
  use += "            [--screenshots <prefix> [--nevents <n>] [--views <views>] [--width <pixels>]\n";
  use += "            [--focus <cluster|track|track+cluster|all>[:<scale>]] [--camera <view>=<values>]]\n\n";
  use += "-h|--help           : print this help, with the default values of the options, and exit\n";
  use += "--nocache           : read the full G4 geometry, not the one without the volumes that are never drawn\n";
  use += "                      from the geometry cache (slower, but all the volumes can be turned on in the browser)\n";
  use += "-g|--geometry <geomFile.gdml|root> : the G4 geometry of the detector, GDML (e.g. written by ddsim)\n";
  use += "                      or ROOT written by util/gdml2eve.C (searched also in the installation directory;\n";
  use += "                      if it does not exist, only the readout and the event are drawn)\n";
  use += "--constants <constants.json> : the constants of the geometry and of the readout (dimensions,\n";
  use += "                      segmentation, ...; searched also in the installation directory). Default:\n";
  use += "                      <geomFile>.constants.json, with <geomFile> without .gdml/.root, if it exists, otherwise\n";
  use += "                      the values in the code (for ALLEGRO o1_v03)\n";
  use += "--writeconstants <constants.json> : write the constants of the geometry used to a file\n";
  use += "-e|--events <eventFile.root> : the events to display (without it, only the detector is shown)\n";
  use += "-c|--config <configFile.json> : the configuration of the display (collections to draw, energy\n";
  use += "                      thresholds, ...; searched also in the installation directory). Default:\n";
  use += "                      config_o2.json for the ALLEGRO o2 models (geometry file with _o2_ in its name,\n";
  use += "                      straw tube tracker), config_o1.json otherwise (drift chamber)\n";
  use += "--set <key>=<value> : set a parameter of the configuration (overriding the configuration file),\n";
  use += "                      e.g. --set drawCaloClusters=true or --set hiddenSubDetectors=vtx,dch (can be repeated)\n";
  use += "-s|--skipEvents <nevents> : start from event <nevents> (the first one is 0)\n";
  use += "--debug             : display extended information on the console during execution\n";
  use += "                      (including the warnings of ROOT about the classes of the event file without a dictionary)\n";
  use += "--screenshots <prefix> : save the views of the events to <prefix>_ev<event>_<view>.png and exit\n";
  use += "                      (still needs an X display, e.g. a VNC session)\n";
  use += "--nevents <n>       : number of events for the screenshots, starting from the first one (-s) (default 1)\n";
  use += "--views <views>     : comma-separated views for the screenshots: 3d, rhophi, rhoz (default all)\n";
  use += "--width <pixels>    : width of the screenshots (default 1920)\n";
  use += "--focus <cluster|track|track+cluster|all>[:<scale>] : frame the most energetic cluster, charged particle,\n";
  use += "                      or both, in the projections of the screenshots, with their box scaled by <scale> filling\n";
  use += "                      the image (default 2 for clusters, 1.2 otherwise), or the full detector (default); the 3D\n";
  use += "                      view is not changed\n";
  use += "--camera <view>=<values> : set the camera of a view in the screenshots (overriding --focus):\n";
  use += "                      rhophi=<x>,<y>,<zoom>  rhoz=<z>,<rho>,<zoom>\n";
  use += "                      3d=<fov>,<center x,y,z>,<eye x,y,z>,<up x,y,z>\n";
  use += "                      (the Camera button of the display prints them for the current view; can be repeated)\n\n";

  if (verbose)
  {
    use += "Default values for options with parameters:\n\n";
    use += "  geomFile: ";
    use += aDisplay.geomFile;
    use += "\n";
    use += "  eventFile: ";
    use += aDisplay.evtFile;
    use += "\n";
    use += "  configFile: ";
    use += configFile.empty() ? defaultConfigFile(aDisplay.geomFile) : configFile;
    use += "\n";
    use += "\n";
  }
  return use;
}

// ROOT error handler that hides the warnings about the classes of the event
// file without a dictionary (e.g. "Warning in <TClass::Init>: no dictionary
// for class edm4hep::TrackData is available"): calodisplay reads the branches
// of the file one by one and does not need the dictionaries of EDM4hep
void hideMissingDictionaryWarnings(int level, Bool_t abort, const char *location, const char *msg)
{
  if (level == kWarning && location && msg && std::strcmp(location, "TClass::Init") == 0 &&
      std::strncmp(msg, "no dictionary for class", 23) == 0)
    return;
  DefaultErrorHandler(level, abort, location, msg);
}

// start the display; returns false if it fails (e.g. if the constants of the
// geometry are not valid)
bool startDisplay(EventDisplay& display, int skipEvents)
{
  // (the warnings are shown with --debug)
  if (!display.debug)
    SetErrorHandler(hideMissingDictionaryWarnings);
  try
  {
    display.startDisplay(skipEvents);
  }
  catch (const std::exception &x)
  {
    std::cerr << "ERROR: " << x.what() << std::endl;
    return false;
  }
  return true;
}

int main(int argc, char *argv[])
{

  EventDisplay display;
  int skipEvents = 0;

  // screenshots mode
  std::string screenshotPrefix;
  int screenshotEvents = 1;
  std::vector<std::string> screenshotViews = {"3d", "rhophi", "rhoz"};
  int screenshotWidth = 1920;

  // to find the files distributed with calodisplay (icons, field map, ..)
  PathUtils::setInstallDir(argv[0]);

  // parse the command line
  const std::vector<std::string_view> args(argv + 1, argv + argc);

  // check if -h option, in that case print usage and exit
  for (auto arg : args)
  {
    if (arg == "-h" || arg == "--help")
    {
      std::cout << usage(true) << std::endl;
      exit(0);
    }
  }

  // check if -c or --config options, to load default configuration (and the
  // geometry file, which sets the configuration if it is not given)
  std::string geomFileForConfig = display.geomFile;
  for (unsigned int i = 0; i < args.size(); i++)
  {
    std::string_view arg = args[i];
    if (arg == "-c" || arg == "--config" || arg == "-g" || arg == "--geometry")
    {
      if (i == args.size() - 1)
      {
        throw std::runtime_error("missing file after " + std::string(arg) + " option!");
      }
      else if (arg == "-c" || arg == "--config")
      {
        configFile = args[i+1];
      }
      else
      {
        geomFileForConfig = args[i+1];
      }
    }
  }
  if (configFile.empty())
    configFile = defaultConfigFile(geomFileForConfig);

  // check that config file exists (also in the installation directory)
  configFile = PathUtils::findFile(configFile);
  if (configFile != "" && !std::filesystem::exists(configFile))
  {
    std::cerr << "Config file " << configFile << " does not exist!!!" << std::endl;
    return EXIT_FAILURE;
  }

  // load default configuration
  if (configFile != "" && !displayConfig.readFromFile(configFile))
  {
    return EXIT_FAILURE;
  }
  
 
  // parse the other arguments
  try
  {
    for (unsigned int i = 0; i < args.size(); i++)
    {
      std::string_view arg = args[i];

      if (arg == "--set")
      {
        if (i == args.size() - 1)
          throw std::runtime_error("missing <key>=<value> after --set option!");
        i++;
        std::string setting(args[i]);
        size_t eq = setting.find('=');
        if (eq == std::string::npos || eq == 0)
          throw std::runtime_error("expected <key>=<value> after --set option, got " + setting);
        std::string key = setting.substr(0, eq);
        if (displayConfig.configMap.count(key) == 0)
          std::cout << "WARNING: --set: " << key << " is not in the configuration, adding it" << std::endl;
        displayConfig.setStringConfig(key, setting.substr(eq + 1));
        continue;
      }

      else if (arg == "--screenshots" || arg == "--nevents" || arg == "--views" || arg == "--width" ||
               arg == "--focus" || arg == "--camera")
      {
        if (i == args.size() - 1)
          throw std::runtime_error("missing value after " + std::string(arg) + " option!");
        i++;
        const std::string value(args[i]);
        if (arg == "--screenshots")
          screenshotPrefix = value;
        else if (arg == "--nevents")
          screenshotEvents = std::stoi(value);
        else if (arg == "--width")
          screenshotWidth = std::stoi(value);
        else if (arg == "--focus")
        {
          const size_t colon = value.find(':');
          display.cameraFocus = value.substr(0, colon);
          if (colon != std::string::npos)
            display.cameraFocusScale = std::stod(value.substr(colon + 1));
          if (display.cameraFocus != "cluster" && display.cameraFocus != "track" &&
              display.cameraFocus != "track+cluster" && display.cameraFocus != "all")
            throw std::runtime_error("unknown focus " + display.cameraFocus + " (cluster, track, track+cluster or all)");
        }
        else if (arg == "--camera")
        {
          const size_t eq = value.find('=');
          if (eq == std::string::npos)
            throw std::runtime_error("--camera needs <view>=<values>");
          std::vector<double> values;
          std::stringstream ss(value.substr(eq + 1));
          std::string number;
          while (std::getline(ss, number, ','))
            values.push_back(std::stod(number));
          display.cameraSettings[value.substr(0, eq)] = values;
        }
        else
        {
          screenshotViews.clear();
          std::stringstream ss(value);
          std::string view;
          while (std::getline(ss, view, ','))
            screenshotViews.push_back(view);
        }
        continue;
      }

      else if (arg == "--nocache")
      {
        display.useGeometryCache = false;
        continue;
      }

      else if (arg == "--debug")
      {
        display.debug = true;
        continue;
      }

      else if (arg == "-g" || arg == "--geometry")
      {
        if (i == args.size() - 1)
        {
          throw std::runtime_error("missing geometry file after -g/--geometry option!");
        }
        else
        {
          i++;
          display.geomFile = args[i];
        }
        continue;
      }

      else if (arg == "--constants" || arg == "--writeconstants")
      {
        if (i == args.size() - 1)
          throw std::runtime_error("missing file after " + std::string(arg) + " option!");
        i++;
        if (arg == "--constants")
          display.constantsFile = args[i];
        else
          display.constantsOutFile = args[i];
        continue;
      }

      else if (arg == "-e" || arg == "--events")
      {
        if (i == args.size() - 1)
        {
          throw std::runtime_error("missing event file after -e/--events option!");
        }
        else
        {
          i++;
          display.evtFile = args[i];
          std::string s(args[i]);
          displayConfig.setStringConfig("eventFile", s);
        }
        continue;
      }

      else if (arg == "-c" || arg == "--config")
      {
        i++;
        continue;
      }

      else if (arg == "-s" || arg == "--skipEvents")
      {
        if (i == args.size() - 1)
        {
          throw std::runtime_error("missing number of events to skip after -s/--skipEvents option!");
        }
        else
        {
          i++;
          skipEvents = stoi(string(args[i]));
          if (skipEvents < 0)
            skipEvents = 0;
        }
        continue;
      }

      else
      {
        std::cerr << "Unknown option " << arg << std::endl;
        std::cerr << usage() << std::endl;
        return EXIT_FAILURE;
      }
    }
  }
  catch (const std::exception &x)
  {
    std::cerr << "Exception: " << x.what() << '\n';
    std::cerr << usage() << std::endl;
    return EXIT_FAILURE;
  }

  // check if the files exist (the geometry also in the installation
  // directory; without it, the volumes of the detector are not drawn)
  display.geomFile = PathUtils::findFile(display.geomFile);
  // the constants of the geometry: the file given, or the one next to the
  // geometry file, if it exists
  if (display.constantsFile != "")
  {
    display.constantsFile = PathUtils::findFile(display.constantsFile);
    if (!std::filesystem::exists(display.constantsFile))
    {
      std::cerr << "Geometry constants file " << display.constantsFile << " does not exist!!!" << std::endl;
      return EXIT_FAILURE;
    }
  }
  else
  {
    std::string stem = display.geomFile;
    for (const std::string ext : {".root", ".gdml"})
      if (stem.size() > ext.size() && stem.compare(stem.size() - ext.size(), ext.size(), ext) == 0)
        stem.resize(stem.size() - ext.size());
    if (std::filesystem::exists(stem + ".constants.json"))
      display.constantsFile = stem + ".constants.json";
  }
  if (display.evtFile != "" && !std::filesystem::exists(display.evtFile))
  {
    std::cerr << "Event file " << display.evtFile << " does not exist!!!" << std::endl;
    return EXIT_FAILURE;
  }

  // store event file and geom file in config
  displayConfig.setStringConfig("geometryFile", display.geomFile);
  displayConfig.setStringConfig("geometryConstantsFile", display.constantsFile);
  displayConfig.setStringConfig("eventFile", display.evtFile);
  displayConfig.setStringConfig("configFile", configFile);
  
  // print the configuration
  displayConfig.print();

  // start the application
  // ROOT gets only the name of the program, not the options of calodisplay
  // (argc = 0 makes ROOT 6.42 crash: TApplication::GetOptions parses
  // argc - 1 arguments after argv[0])
  static char appName[] = "calodisplay";
  static char *appArgv[] = {appName, nullptr};
  argc = 1;
  argv = appArgv;
  if (screenshotPrefix != "")
  {
    // (not a TRint, which would quit at the end of the standard input, e.g.
    // when run from a script)
    TApplication *app = new TApplication("display", &argc, argv);
    if (!startDisplay(display, skipEvents))
      return EXIT_FAILURE;
    display.saveScreenshots(screenshotPrefix, skipEvents, screenshotEvents, screenshotViews, screenshotWidth);
    app->Terminate(0);
  }
  TRint *app = new TRint("display", &argc, argv);
  // ignore the resizes of the terminal while the display starts: the handler
  // of the ROOT prompt is not async-signal-safe (it calls setenv), and if it
  // interrupts an allocation, e.g. during the long projection of the
  // geometry, the application hangs
  auto resizeHandler = std::signal(SIGWINCH, SIG_IGN);
  if (!startDisplay(display, skipEvents))
    return EXIT_FAILURE;
  std::signal(SIGWINCH, resizeHandler);
  app->Run();
  return 0;
}
