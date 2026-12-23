/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// namespace ParticleUtils: names of the particles from their PDG ID
//
/******************************************************************************/

#include "ParticleUtils.h"

#include <unordered_map>

namespace
{
// subscripts and superscripts as in TLatex (see TGLTextLabel), the
// antiparticles with a combining overline, the charges with a minus sign
const std::unordered_map<int, std::wstring> names =
{
  {111, L"\u03c0^{0}"},          // pi0
  {211, L"\u03c0^{+}"},          // pi+
  {-211, L"\u03c0^{\u2212}"},    // pi-
  {22, L"\u03b3"},               // gamma
  {11, L"e^{\u2212}"},           // e-
  {-11, L"e^{+}"},               // e+
  {13, L"\u03bc^{\u2212}"},      // mu-
  {-13, L"\u03bc^{+}"},          // mu+
  {130, L"K^{0}_{L}"},           // K0L
  {310, L"K^{0}_{S}"},           // K0S
  {311, L"K^{0}"},               // K0
  {-311, L"K\u0305^{0}"},        // anti-K0
  {321, L"K^{+}"},               // K+
  {-321, L"K^{\u2212}"},         // K-
  {2212, L"p"},                  // proton
  {-2212, L"p\u0305"},           // antiproton
  {2112, L"n"},                  // neutron
  {-2112, L"n\u0305"},           // antineutron
  {3122, L"\u039b"},             // Lambda
  {-3122, L"\u039b\u0305"},      // anti-Lambda
  {12, L"\u03bd_{e}"},           // nu_e
  {-12, L"\u03bd\u0305_{e}"},    // anti-nu_e
  {14, L"\u03bd_{\u03bc}"},      // nu_mu
  {-14, L"\u03bd\u0305_{\u03bc}"}, // anti-nu_mu
  {16, L"\u03bd_{\u03c4}"},      // nu_tau
  {-16, L"\u03bd\u0305_{\u03c4}"}  // anti-nu_tau
};
}

std::wstring ParticleUtils::name(int pdg)
{
  auto it = names.find(pdg);

  if (it != names.end())
    return it->second;

  return L"PDG " + std::to_wstring(pdg);
}
