/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// GdmlGeometry: the geometry of the detector from a GDML file, converted to
// the tree of TEveGeoShapeExtract read by calodisplay
//
/******************************************************************************/

#include "GdmlGeometry.h"

#include <TBufferFile.h>
#include <TColor.h>
#include <TEveGeoNode.h>
#include <TEveGeoPolyShape.h>
#include <TEveGeoShape.h>
#include <TEveGeoShapeExtract.h>
#include <TEvePad.h>
#include <TEveTrans.h>
#include <TGLFaceSet.h>
#include <TGLScenePad.h>
#include <TGeoCompositeShape.h>
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TList.h>
#include <TROOT.h>

#include <iostream>
#include <map>

namespace
{
// the conversion of the nodes of a geometry to extracts
struct Converter
{
  std::map<TGeoVolume*, TGeoShape*> tessellations; // per composite volume (nullptr if it failed)
  long nCompositePlacements = 0;

  // the tessellation of the composite shape of a volume, as in
  // TEveGeoNode::DumpShapeTree, made only the first time
  TGeoShape* tessellation(TGeoVolume* tvolume)
  {
    auto it = tessellations.find(tvolume);
    if (it != tessellations.end())
      return it->second;

    TGeoShape* tshape = tvolume->GetShape();
    TEvePad pad;
    TEvePadHolder gpad(kFALSE, &pad);
    pad.Add(tshape);
    TGLScenePad scene_pad(&pad);
    pad.SetViewer3D(&scene_pad);
    {
      TEveGeoManagerHolder gmgr(tvolume->GetGeoManager(), TEveGeoNode::GetCSGExportNSeg());
      gGeoManager->SetPaintVolume(tvolume);
      TGeoMatrix* gst = TGeoShape::GetTransform();
      TGeoShape::SetTransform(TEveGeoShape::GetGeoHMatrixIdentity());
      scene_pad.BeginScene();
      dynamic_cast<TGeoCompositeShape*>(tshape)->PaintComposite();
      scene_pad.EndScene();
      TGeoShape::SetTransform(gst);
    }
    pad.SetViewer3D(nullptr);

    TEveGeoPolyShape* egps = nullptr;
    if (TGLFaceSet* fs = dynamic_cast<TGLFaceSet*>(scene_pad.FindLogical(tvolume)))
    {
      egps = new TEveGeoPolyShape();
      egps->SetFromFaceSet(fs);
    }
    else
      std::cout << "WARNING: failed extracting the CSG tessellation of " << tvolume->GetName()
                << ", skipping its placements and their sub-trees" << std::endl;
    tessellations[tvolume] = egps;
    return egps;
  }

  // the extract of a node and of all its daughters
  TEveGeoShapeExtract* dump(TGeoNode* tnode, TEveGeoShapeExtract* parent)
  {
    TGeoVolume* tvolume = tnode->GetVolume();
    TGeoShape* tshape = tvolume->GetShape();
    if (tshape->IsComposite())
    {
      nCompositePlacements++;
      tshape = tessellation(tvolume);
      if (!tshape)
        return nullptr;
    }

    TEveTrans trans;
    if (parent)
      trans.SetFromArray(parent->GetTrans());
    TGeoMatrix* gm = tnode->GetMatrix();
    const Double_t* rm = gm->GetRotationMatrix();
    const Double_t* tv = gm->GetTranslation();
    TEveTrans t;
    t(1, 1) = rm[0]; t(1, 2) = rm[1]; t(1, 3) = rm[2];
    t(2, 1) = rm[3]; t(2, 2) = rm[4]; t(2, 3) = rm[5];
    t(3, 1) = rm[6]; t(3, 2) = rm[7]; t(3, 3) = rm[8];
    t(1, 4) = tv[0]; t(2, 4) = tv[1]; t(3, 4) = tv[2];
    trans *= t;

    TEveGeoShapeExtract* gse = new TEveGeoShapeExtract(tnode->GetName(), tnode->GetTitle());
    gse->SetTrans(trans.Array());
    Int_t ci = tvolume->GetLineColor();
    Char_t transp = tvolume->GetTransparency();
    TColor* c = gROOT->GetColor(ci);
    Float_t rgba[4] = {1, 0, 0, 1.0f - transp / 100.0f};
    if (c)
    {
      rgba[0] = c->GetRed();
      rgba[1] = c->GetGreen();
      rgba[2] = c->GetBlue();
    }
    gse->SetRGBA(rgba);
    rgba[3] = 1;
    c = gROOT->GetColor(TColor::GetColorDark(ci));
    if (c)
    {
      rgba[0] = c->GetRed();
      rgba[1] = c->GetGreen();
      rgba[2] = c->GetBlue();
    }
    gse->SetRGBALine(rgba);
    gse->SetRnrSelf(tnode->IsVisible() && tvolume->IsVisible());
    gse->SetRnrElements(tnode->IsVisDaughters() && tvolume->IsVisDaughters());
    gse->SetRnrFrame(kTRUE);
    gse->SetMiniFrame(kTRUE);
    gse->SetShape(tshape);

    if (tnode->GetNdaughters() > 0)
    {
      TList* ele = new TList();
      gse->SetElements(ele);
      ele->SetOwner(true);
      for (int i = 0; i < tnode->GetNdaughters(); i++)
        dump(tnode->GetDaughter(i), gse);
    }

    if (parent)
      parent->GetElements()->Add(gse);
    return gse;
  }
};

// delete an extract and its children, but not their shapes
void deleteWithoutShapes(TEveGeoShapeExtract* extract)
{
  if (extract->HasElements())
  {
    for (TObject* obj : *extract->GetElements())
      deleteWithoutShapes(static_cast<TEveGeoShapeExtract*>(obj));
    extract->GetElements()->Clear("nodelete");
  }
  extract->SetShape(nullptr);
  delete extract;
}
} // namespace

TGeoManager* GdmlGeometry::import(const std::string& gdmlFile)
{
  TGeoManager* geo = TGeoManager::Import(gdmlFile.c_str());
  if (!geo)
    return nullptr;
  geo->DefaultColors();
  geo->SetNsegments(200);
  return geo;
}

TEveGeoShapeExtract* GdmlGeometry::extract(TGeoNode* node, std::vector<TGeoShape*>& tessellations,
                                           long* nCompositePlacements)
{
  Converter converter;
  TEveGeoShapeExtract* gse = converter.dump(node, nullptr);
  for (const auto& [volume, shape] : converter.tessellations)
    if (shape)
      tessellations.push_back(shape);
  if (nCompositePlacements)
    *nCompositePlacements = converter.nCompositePlacements;
  return gse;
}

TEveGeoShapeExtract* GdmlGeometry::read(const std::string& gdmlFile)
{
  TGeoManager* previous = gGeoManager;
  TGeoManager* geo = import(gdmlFile);
  if (!geo)
  {
    gGeoManager = previous;
    return nullptr;
  }
  std::vector<TGeoShape*> tessellations;
  TEveGeoShapeExtract* gse = extract(geo->GetTopNode(), tessellations);

  // a copy of the extracts independent of the geometry, through a buffer in
  // memory: the same as if they were written to a file and read back
  TBufferFile buffer(TBuffer::kWrite);
  if (gse)
  {
    buffer.WriteObject(gse);
    deleteWithoutShapes(gse);
  }
  // (the tessellations are deleted with the geometry if they were added to
  // its shapes)
  for (TGeoShape* shape : tessellations)
    if (geo->GetListOfShapes()->IndexOf(shape) < 0)
      delete shape;
  delete geo;
  gGeoManager = previous;
  if (!gse)
    return nullptr;
  buffer.SetReadMode();
  buffer.SetBufferOffset(0);
  return static_cast<TEveGeoShapeExtract*>(buffer.ReadObject(TEveGeoShapeExtract::Class()));
}

bool GdmlGeometry::isGdml(const std::string& geomFile)
{
  const std::string ext = ".gdml";
  return geomFile.size() > ext.size() && geomFile.compare(geomFile.size() - ext.size(), ext.size(), ext) == 0;
}
