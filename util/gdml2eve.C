/******************************************************************************/
// Convert the GDML geometry of the detector to ROOT (EVE)
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// Writes the TEveGeoShapeExtract tree of the full detector ("world") that
// calodisplay reads from a ROOT geometry file. calodisplay can also read the
// GDML file directly, with the same code (src/GdmlGeometry.cpp): see there
// for the conversion, which is much faster than gdmltoroot.C
// (TEveGeoNode::SaveExtract), and writes a file about 10 times smaller.
// No display is needed.
//
// It is compiled by the Makefile of calodisplay into the executable
// dist/gdml2eve (in the PATH after sourcing setup.sh):
//   gdml2eve inFile.gdml outFile.root
// or it can be run as a ROOT macro:
//   root -l -b -q 'gdml2eve.C+("inFile.gdml", "outFile.root")'
//
/******************************************************************************/

#include "../src/GdmlGeometry.cpp"

#include <TFile.h>
#include <TStopwatch.h>

// returns false if the GDML file cannot be read or the ROOT file cannot be written
bool convertGdml(const char *inFile, const char *outFile)
{
  TStopwatch watch;
  watch.Start();
  TGeoManager *geo = GdmlGeometry::import(inFile);
  if (!geo)
  {
    std::cerr << "ERROR: cannot read the GDML file " << inFile << std::endl;
    return false;
  }
  std::cout << "imported in " << watch.RealTime() << " s" << std::endl;

  watch.Start();
  std::vector<TGeoShape *> tessellations;
  long nCompositePlacements = 0;
  TEveGeoShapeExtract *gse = GdmlGeometry::extract(geo->GetTopNode(), tessellations, &nCompositePlacements);
  if (!gse)
  {
    std::cerr << "ERROR: cannot convert the world volume of " << inFile << std::endl;
    return false;
  }
  std::cout << "extracts made in " << watch.RealTime() << " s (" << nCompositePlacements
            << " composite placements, " << tessellations.size() << " composite volumes)" << std::endl;

  watch.Start();
  TFile f(outFile, "RECREATE");
  if (f.IsZombie() || gse->Write("world") <= 0)
  {
    std::cerr << "ERROR: cannot write the ROOT file " << outFile << std::endl;
    return false;
  }
  f.Close();
  std::cout << "written to " << outFile << " in " << watch.RealTime() << " s" << std::endl;
  return true;
}

// the ROOT macro
void gdml2eve(const char *inFile, const char *outFile)
{
  convertGdml(inFile, outFile);
}

// the executable (not when the macro is compiled by ACLiC or interpreted)
#if !defined(__CLING__) && !defined(__ACLIC__)
int main(int argc, char *argv[])
{
  if (argc != 3)
  {
    std::cerr << "usage: gdml2eve <inFile.gdml> <outFile.root>" << std::endl
              << "convert the GDML geometry of the detector to the ROOT geometry file read by calodisplay"
              << std::endl;
    return 1;
  }
  return convertGdml(argv[1], argv[2]) ? 0 : 1;
}
#endif
