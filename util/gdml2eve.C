/******************************************************************************/
// Convert the GDML geometry of the detector to ROOT (EVE)
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// Writes the TEveGeoShapeExtract tree of the full detector ("world") read by
// calodisplay. Same output as gdmltoroot.C (TEveGeoNode::SaveExtract), but
// the tessellation of each composite shape (CSG, the slow part) is made once
// per volume and shared by all its placements, instead of once per placement:
// e.g. ALLEGRO o1_v04 (1M volumes, 400k placements of 358 composite shapes,
// including the cells of the drift chamber) is converted in 20 s instead of
// more than 20 minutes, and the file is about 10 times smaller.
//
// Run with (a display is needed)
// root -l -q 'gdml2eve.C+("inFile.gdml", "outFile.root")'
//
/******************************************************************************/

#include <TColor.h>
#include <TEveGeoNode.h>
#include <TEveGeoPolyShape.h>
#include <TEveGeoShape.h>
#include <TEveGeoShapeExtract.h>
#include <TEveManager.h>
#include <TEvePad.h>
#include <TEveTrans.h>
#include <TFile.h>
#include <TGLFaceSet.h>
#include <TGLScenePad.h>
#include <TGeoCompositeShape.h>
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TList.h>
#include <TROOT.h>
#include <TStopwatch.h>
#include <iostream>
#include <map>

namespace {

std::map<TGeoVolume *, TGeoShape *> tessellations; // per composite volume
long nComposite = 0;

// the tessellation of the composite shape of a volume, as in
// TEveGeoNode::DumpShapeTree, made only the first time
TGeoShape *tessellation(TGeoVolume *tvolume)
{
  auto it = tessellations.find(tvolume);
  if (it != tessellations.end())
    return it->second;

  TGeoShape *tshape = tvolume->GetShape();
  TEvePad pad;
  TEvePadHolder gpad(kFALSE, &pad);
  pad.Add(tshape);
  TGLScenePad scene_pad(&pad);
  pad.SetViewer3D(&scene_pad);
  {
    TEveGeoManagerHolder gmgr(tvolume->GetGeoManager(), TEveGeoNode::GetCSGExportNSeg());
    gGeoManager->SetPaintVolume(tvolume);
    TGeoMatrix *gst = TGeoShape::GetTransform();
    TGeoShape::SetTransform(TEveGeoShape::GetGeoHMatrixIdentity());
    scene_pad.BeginScene();
    dynamic_cast<TGeoCompositeShape *>(tshape)->PaintComposite();
    scene_pad.EndScene();
    TGeoShape::SetTransform(gst);
  }
  pad.SetViewer3D(nullptr);

  TEveGeoPolyShape *egps = nullptr;
  if (TGLFaceSet *fs = dynamic_cast<TGLFaceSet *>(scene_pad.FindLogical(tvolume)))
  {
    egps = new TEveGeoPolyShape();
    egps->SetFromFaceSet(fs);
  }
  else
    std::cout << "Warning: failed extracting the CSG tessellation of " << tvolume->GetName()
              << ", skipping its placements and their sub-trees" << std::endl;
  tessellations[tvolume] = egps;
  return egps;
}

// the extract of a node and of all its daughters, as TEveGeoNode::DumpShapeTree
// for a TEveGeoNode expanded to all the daughters (leafs_only = false)
TEveGeoShapeExtract *dump(TGeoNode *tnode, TEveGeoShapeExtract *parent)
{
  TGeoVolume *tvolume = tnode->GetVolume();
  TGeoShape *tshape = tvolume->GetShape();
  if (tshape->IsComposite())
  {
    nComposite++;
    tshape = tessellation(tvolume);
    if (!tshape)
      return nullptr;
  }

  TEveTrans trans;
  if (parent)
    trans.SetFromArray(parent->GetTrans());
  TGeoMatrix *gm = tnode->GetMatrix();
  const Double_t *rm = gm->GetRotationMatrix();
  const Double_t *tv = gm->GetTranslation();
  TEveTrans t;
  t(1, 1) = rm[0]; t(1, 2) = rm[1]; t(1, 3) = rm[2];
  t(2, 1) = rm[3]; t(2, 2) = rm[4]; t(2, 3) = rm[5];
  t(3, 1) = rm[6]; t(3, 2) = rm[7]; t(3, 3) = rm[8];
  t(1, 4) = tv[0]; t(2, 4) = tv[1]; t(3, 4) = tv[2];
  trans *= t;

  TEveGeoShapeExtract *gse = new TEveGeoShapeExtract(tnode->GetName(), tnode->GetTitle());
  gse->SetTrans(trans.Array());
  Int_t ci = tvolume->GetLineColor();
  Char_t transp = tvolume->GetTransparency();
  TColor *c = gROOT->GetColor(ci);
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
    TList *ele = new TList();
    gse->SetElements(ele);
    ele->SetOwner(true);
    for (int i = 0; i < tnode->GetNdaughters(); i++)
      dump(tnode->GetDaughter(i), gse);
  }

  if (parent)
    parent->GetElements()->Add(gse);
  return gse;
}

} // namespace

void gdml2eve(const char *inFile, const char *outFile)
{
  TEveManager::Create();
  TStopwatch watch;
  watch.Start();
  gGeoManager = TGeoManager::Import(inFile);
  if (!gGeoManager)
    return;
  gGeoManager->DefaultColors();
  gGeoManager->SetNsegments(200);
  std::cout << "imported in " << watch.RealTime() << " s" << std::endl;

  watch.Start();
  TEveGeoShapeExtract *gse = dump(gGeoManager->GetTopNode(), nullptr);
  std::cout << "extracts made in " << watch.RealTime() << " s (" << nComposite
            << " composite placements, " << tessellations.size() << " composite volumes)" << std::endl;

  watch.Start();
  TFile f(outFile, "RECREATE");
  gse->Write("world");
  f.Close();
  std::cout << "written to " << outFile << " in " << watch.RealTime() << " s" << std::endl;
}
