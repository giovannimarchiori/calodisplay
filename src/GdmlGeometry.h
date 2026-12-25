/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// GdmlGeometry: the geometry of the detector from a GDML file (e.g. written by
// ddsim with --geometry.dumpGDML), converted to the tree of
// TEveGeoShapeExtract read by calodisplay. It is the same as the one of the
// ROOT geometry files written by util/gdml2eve.C, which uses this code.
//
// The conversion is the same as TEveGeoNode::SaveExtract, but the
// tessellation of each composite shape (CSG, the slow part) is made once per
// volume and shared by all its placements, instead of once per placement:
// e.g. ALLEGRO o1_v04 (1M volumes, 400k placements of 358 composite shapes,
// including the cells of the drift chamber) is converted in a few seconds
// instead of more than 20 minutes.
//
/******************************************************************************/

#ifndef GDMLGEOMETRY_H
#define GDMLGEOMETRY_H

#include <string>
#include <vector>

class TEveGeoShapeExtract;
class TGeoManager;
class TGeoNode;
class TGeoShape;

namespace GdmlGeometry
{
// import a GDML file into a new TGeoManager (which becomes gGeoManager),
// with the default colours and 200 segments for the round shapes; nullptr if
// the file cannot be read
TGeoManager* import(const std::string& gdmlFile);

// the extract of a node of a geometry and of all its daughters, as
// TEveGeoNode::DumpShapeTree for a TEveGeoNode expanded to all its daughters.
// The extracts use the shapes of the geometry, except for the composite
// shapes, replaced by their tessellations, which are added to tessellations
// (owned by the caller). nCompositePlacements (if not null) is set to the
// number of placements of composite shapes. (No display nor TEveManager is
// needed.)
TEveGeoShapeExtract* extract(TGeoNode* node, std::vector<TGeoShape*>& tessellations,
                             long* nCompositePlacements = nullptr);

// the extract of the world volume of a GDML file, independent of the geometry
// imported (which is deleted): as if read from the ROOT file written by
// util/gdml2eve.C. nullptr if the file cannot be read.
TEveGeoShapeExtract* read(const std::string& gdmlFile);

// whether a geometry file is a GDML file (from its extension)
bool isGdml(const std::string& geomFile);
}

#endif
