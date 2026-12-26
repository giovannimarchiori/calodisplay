/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// class MagField: magnetic field of an ideal solenoid (uniform field inside,
// return field outside), for the propagation of the tracks
//
/******************************************************************************/

#include "MagField.h"
#include <iostream>

MagField::MagField(double Bi, double Bo, double z, double R, double Rout):
  m_magnetIsOn(true),
  m_reverse(false),
  Bin(Bi),
  Bout(Bo),
  zmax(z),
  Rmax(R),
  RmaxOut(Rout)
{};

MagField::~MagField()
{};

void MagField::setMagnetState(bool state)
{
  if (state != m_magnetIsOn)
    {
      if ( state )
	std::cout << "Magnet state is changed to ON" << std::endl;
      else
	std::cout << "Magnet state is changed to OFF" << std::endl;
    }
  m_magnetIsOn = state;
}

bool MagField::isMagnetOn() const
{
  return m_magnetIsOn;
}

void MagField::setReverseState(bool state)
{
  m_reverse = state;
}

bool MagField::isReverse() const
{
  return m_reverse;
}

TEveVectorD MagField::GetFieldD(Double_t x, Double_t y, Double_t z) const
{
  if (!m_magnetIsOn)
    return TEveVectorD(0,0,0);

  if ( TMath::Abs(z) > zmax) {
    return TEveVectorD(0,0,0);
  }

  double R = sqrt(x*x+y*y);
  if (R >= RmaxOut)
    return TEveVectorD(0,0,0);
  double field = (R<Rmax) ? Bin : Bout;
  if (m_reverse) field = -field;
  return TEveVectorD(0,0,field);
};

