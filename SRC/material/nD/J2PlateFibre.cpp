/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// $Revision: 1.3 $
// $Date: 2002-12-05 22:49:09 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/J2PlateFibre.cpp,v $

// Written: MHS
// Created: Aug 2001
//
// Description: Elastic isotropic model where stress 
// components 22, 33, 13, and 23 are condensed out.

#include <J2PlateFibre.h>           
#include <Channel.h>
#include <string.h>
#include <math.h>
#include <float.h>

#include <OPS_Globals.h>
#include <elementAPI.h>
#include <string.h>
#include <stdlib.h>

//#include <R3vectors.h>

Vector J2PlateFibre::sigma(5);
Matrix J2PlateFibre::D(5,5);

void *
OPS_J2PlateFibreMaterial(void)
{
  NDMaterial *theMaterial = 0;
  
  int numArgs = OPS_GetNumRemainingInputArgs();
  
  if (numArgs < 6) {
    opserr << "Want: nDMaterial J2PlateFibre $tag $E $v $sigmaY $Hiso $Hkin <$rho $sigmaYn>" << endln;
    return 0;	
  }
  
  int iData[1];
  double dData[7];
  dData[5] = 0.0;
  
  int numData = 1;
  if (OPS_GetInt(&numData, iData) != 0) {
    opserr << "WARNING invalid integer tag: nDMaterial J2PlateFibre \n";
    return 0;
  }
  
  numData = 5;
  if (OPS_GetDouble(&numData, dData) != 0) {
    opserr << "WARNING invalid data: nDMaterial J2PlateFibre : " << iData[0] <<"\n";
    return 0;
  }  

  if (numArgs > 6) {
    numData = 1;
    if (OPS_GetDouble(&numData, &dData[5]) != 0) {
      opserr << "WARNING invalid data: nDMaterial J2PlateFibre : " << iData[0] <<"\n";
      return 0;
    }
  }

  dData[6] = dData[2];
  if (numArgs > 7) {
    numData = 1;
    if (OPS_GetDouble(&numData, &dData[6]) != 0) {
      opserr << "WARNING invalid data: nDMaterial J2PlateFibre : " << iData[0] <<"\n";
      return 0;
    }
  }  
  
  theMaterial = new J2PlateFibre(iData[0], dData[0], dData[1], dData[2], dData[3], dData[4],
				 dData[5], dData[6]);
  
  return theMaterial;
}

J2PlateFibre::J2PlateFibre
(int tag, double e, double g, double sy, double hi, double hk, double r, double syn):
  NDMaterial(tag, ND_TAG_J2PlateFibre),
  E(e), nu(g), sigmaY(sy), Hiso(hi), Hkin(hk),
  rho(r), sigmaYn(syn), epsTh(0.0), sigmaYmax(0.0),
  parameterID(0), SHVs(0), Tepsilon(5), dg_n1(0.0)
{
  sigmaY = fabs(sigmaY);
  sigmaYn = fabs(sigmaYn);
  ecFp = 0.0; ecFy = 0.0; ecFu = 0.0; ecN = 0; ecDirty = true;   // (patched)
  
  epsPn[0] = 0.0;
  epsPn[1] = 0.0;
  epsPn[2] = 0.0;
  epsPn[3] = 0.0;
  epsPn[4] = 0.0;

  epsPn1[0] = 0.0;
  epsPn1[1] = 0.0;
  epsPn1[2] = 0.0;
  epsPn1[3] = 0.0;
  epsPn1[4] = 0.0;

  alphan = 0.0;
  alphan1 = 0.0;
}

J2PlateFibre::J2PlateFibre():
  NDMaterial(0, ND_TAG_J2PlateFibre),
  E(0.0), nu(0.0), sigmaY(0.0), Hiso(0.0), Hkin(0.0),
  rho(0.0), sigmaYn(0.0), epsTh(0.0), sigmaYmax(0.0),
  parameterID(0), SHVs(0), Tepsilon(5), dg_n1(0.0)
{
  ecFp = 0.0; ecFy = 0.0; ecFu = 0.0; ecN = 0; ecDirty = true;   // (patched)
  epsPn[0] = 0.0;
  epsPn[1] = 0.0;
  epsPn[2] = 0.0;
  epsPn[3] = 0.0;
  epsPn[4] = 0.0;

  epsPn1[0] = 0.0;
  epsPn1[1] = 0.0;
  epsPn1[2] = 0.0;
  epsPn1[3] = 0.0;
  epsPn1[4] = 0.0;

  alphan = 0.0;
  alphan1 = 0.0;
}

J2PlateFibre::~J2PlateFibre ()
{
  if (SHVs != 0)
    delete SHVs;
}

int
J2PlateFibre::setTrialStrain (const Vector &strain)
{
  Tepsilon = strain;
  Tepsilon(0) -= epsTh; Tepsilon(1) -= epsTh;   // (patched) mechanical = total - thermal

  return 0;
}

int
J2PlateFibre::setTrialStrain (const Vector &strain, const Vector &rate)
{
  Tepsilon = strain;
  Tepsilon(0) -= epsTh; Tepsilon(1) -= epsTh;   // (patched)

  return 0;
}

int
J2PlateFibre::setTrialStrainIncr (const Vector &strain)
{
  return 0;
}

int
J2PlateFibre::setTrialStrainIncr (const Vector &strain, const Vector &rate)
{
  return 0;
}

const Matrix&
J2PlateFibre::getTangent (void)
{
  double twoG = E/(1+nu);
  double G = 0.5*twoG;
  double C00 = E/(1-nu*nu); double C11 = C00;
  double C01 = nu*C00; double C10 = C01;

  double sig[5];
  sig[0] = C00*(Tepsilon(0)-epsPn[0]) + C01*(Tepsilon(1)-epsPn[1]);
  sig[1] = C01*(Tepsilon(0)-epsPn[0]) + C00*(Tepsilon(1)-epsPn[1]);
  sig[2] = G*(Tepsilon(2)-epsPn[2]);
  sig[3] = G*(Tepsilon(3)-epsPn[3]);
  sig[4] = G*(Tepsilon(4)-epsPn[4]);

  /*
  // Get principal stresses
  static Matrix m(3,3);
  m(0,0) = sig[0];
  m(1,1) = sig[1];
  m(2,2) = 0.0;
  m(0,1) = m(1,0) = sig[2];
  m(1,2) = m(2,1) = sig[3];
  m(0,2) = m(2,0) = sig[4];  

  static Vector d(3);
  d = LovelyEig(m);

  double p = (d(0)+d(1)+d(2))/3.0;
  */
  double p = (sig[0]+sig[1])/3.0;
  double Fy = sigmaY;
  if (p < 0)
    Fy = sigmaYn;
  double Hl = Hiso;                                       // (patched) EC3 plateau: yield capped at sigmaYmax
  if (sigmaYmax > 0.0 && Fy + Hiso*alphan >= sigmaYmax) { Fy = sigmaYmax; Hl = 0.0; }
  if (ecFp > 0.0) { double Kc, Hc; ecHard(alphan, Kc, Hc); Fy = Kc - Hc*alphan; Hl = Hc; }   // (patched) EC curve
  
  static const double one3 = 1.0/3;
  static const double two3 = 2.0*one3;
  static const double root23 = sqrt(two3);

  double two3Hkin = two3*Hkin;

  double xsi[5];
  xsi[0] = sig[0] - two3Hkin*(2*epsPn[0]+epsPn[1]);
  xsi[1] = sig[1] - two3Hkin*(2*epsPn[1]+epsPn[0]);
  xsi[2] = sig[2] - one3*Hkin*epsPn[2];
  xsi[3] = sig[3] - one3*Hkin*epsPn[3];
  xsi[4] = sig[4] - one3*Hkin*epsPn[4];

  double q = sqrt(two3*(xsi[0]*xsi[0] + xsi[1]*xsi[1] - xsi[0]*xsi[1]) +
		  2.0*(xsi[2]*xsi[2] + xsi[3]*xsi[3] + xsi[4]*xsi[4]));
  double F = q - root23*(Fy + Hl*alphan);

  if (F < -100*DBL_EPSILON) {
    D.Zero();
    D(0,0) = C00; D(0,1) = C01;
    D(1,0) = C01; D(1,1) = C00;
    D(2,2) = G;
    D(3,3) = G;
    D(4,4) = G;

    epsPn1[0] = epsPn[0];
    epsPn1[1] = epsPn[1];
    epsPn1[2] = epsPn[2];
    epsPn1[3] = epsPn[3];
    epsPn1[4] = epsPn[4];
  }
  else {

    // Solve for dg
    double dg = 0.0;
    const double q0 = q;                                    // (patched)
    static Vector R(6);
    static Vector x(6);
    static Matrix J(6,6);
    static Vector dx(6);
    for (int pass = 0; pass < 2; pass++) {                  // (patched) redo on the plateau if the cap is crossed
    dg = 0.0; q = q0;
    if (ecFp > 0.0) { double Kc, Hc; ecHard(alphan, Kc, Hc); Fy = Kc - Hc*alphan; Hl = Hc; }   // (patched)

    x(0) = xsi[0]; R(0) = 0.0;
    x(1) = xsi[1]; R(1) = 0.0;
    x(2) = xsi[2]; R(2) = 0.0;
    x(3) = xsi[3]; R(3) = 0.0;
    x(4) = xsi[4]; R(4) = 0.0;
    x(5) = dg;     R(5) = q - root23*(Fy + Hl*alphan);   // (patched) = F on pass 0
    if (ecFp > 0.0) { ecReturnMap(xsi, C00, C01, C10, C11, twoG, two3Hkin, x, R, dg, q, Fy, Hl); dg_n1 = dg; }   // (patched) bracketed EC return map


    int iter = 0; int maxIter = 25;
    while (iter < maxIter && R.Norm() > 1.0e-10*(fabs(sigmaY)+fabs(sigmaYn)+1.0)) {   // (patched) relative tolerance
      iter++;

      J(0,0) = 1.0 + dg*(two3*C00-one3*C01+two3Hkin); J(0,1) = dg*(two3*C01-one3*C00);
      J(1,0) = dg*(two3*C10-one3*C11); J(1,1) = 1.0 + dg*(two3*C11-one3*C10+two3Hkin);
      J(2,2) = 1.0 + dg*(twoG+two3Hkin);
      J(3,3) = 1.0 + dg*(twoG+two3Hkin);
      J(4,4) = 1.0 + dg*(twoG+two3Hkin);

      J(0,5) = (two3*C00-one3*C01+two3Hkin)*x(0) + (two3*C01-one3*C00)*x(1);
      J(1,5) = (two3*C10-one3*C11)*x(0) + (two3*C11-one3*C10+two3Hkin)*x(1);
      J(2,5) = (twoG+two3Hkin)*x(2);
      J(3,5) = (twoG+two3Hkin)*x(3);
      J(4,5) = (twoG+two3Hkin)*x(4);

      J(5,0) = (1.0-two3*Hl*dg)*(two3*x(0)-one3*x(1))/q;
      J(5,1) = (1.0-two3*Hl*dg)*(two3*x(1)-one3*x(0))/q;
      J(5,2) = (1.0-two3*Hl*dg)*2.0*x(2)/q;
      J(5,3) = (1.0-two3*Hl*dg)*2.0*x(3)/q;
      J(5,4) = (1.0-two3*Hl*dg)*2.0*x(4)/q;

      J(5,5) = -two3*Hl*q;

      J.Solve(R, dx);
      x.addVector(1.0, dx, -1.0);

      dg = x(5);
      dg_n1 = dg;

      q = sqrt(two3*(x(0)*x(0) + x(1)*x(1) - x(0)*x(1)) + 2.0*(x(2)*x(2) + x(3)*x(3) + x(4)*x(4)));

      R(0) = x(0) - xsi[0] + dg*((two3*C00-one3*C01+two3Hkin)*x(0) + (two3*C01-one3*C00)*x(1));
      R(1) = x(1) - xsi[1] + dg*((two3*C10-one3*C11)*x(0) + (two3*C11-one3*C10+two3Hkin)*x(1));
      R(2) = x(2) - xsi[2] + dg*(twoG+two3Hkin)*x(2);
      R(3) = x(3) - xsi[3] + dg*(twoG+two3Hkin)*x(3);
      R(4) = x(4) - xsi[4] + dg*(twoG+two3Hkin)*x(4);
      R(5) = q - root23*(Fy + Hl*(alphan+dg*root23*q));
      if (ecFp > 0.0) { double ac = alphan+dg*root23*q, Kc, Hc; ecHard(ac, Kc, Hc); Fy = Kc - Hc*ac; Hl = Hc; R(5) = q - root23*Kc; }   // (patched)
    }

    if (iter == maxIter) {
      //opserr << "J2PlateFibre::getTangent -- maxIter reached " << R.Norm() << endln;
    }

    alphan1 = alphan + dg*root23*q;
    if (pass == 0 && sigmaYmax > 0.0 && Hl > 0.0 && Fy + Hl*alphan1 > sigmaYmax) { Fy = sigmaYmax; Hl = 0.0; continue; }
    break;
    }                                                       // (patched) end pass loop

    epsPn1[0] = epsPn[0] + dg*(two3*x(0)-one3*x(1));
    epsPn1[1] = epsPn[1] + dg*(two3*x(1)-one3*x(0));
    epsPn1[2] = epsPn[2] + dg*2.0*x(2);
    epsPn1[3] = epsPn[3] + dg*2.0*x(3);
    epsPn1[4] = epsPn[4] + dg*2.0*x(4);

    double beta = 1.0+dg*two3Hkin;

    //J.Zero();
    J(0,0) = 1.0 + dg*(two3*C00-one3*C01)/beta; J(0,1) = dg*(two3*C01-one3*C00)/beta;
    J(1,0) = dg*(two3*C10-one3*C11)/beta; J(1,1) = 1.0 + dg*(two3*C11-one3*C10)/beta;
    J(2,2) = 1.0 + dg*twoG/beta;
    J(3,3) = 1.0 + dg*twoG/beta;
    J(4,4) = 1.0 + dg*twoG/beta;

    //J(0,5) = ((two3*C00-one3*C01) - dg*(two3*C00-one3*C01)/beta*two3Hkin)*x(0) + 
    //  ((two3*C01-one3*C00) - dg*(two3*C01-one3*C00)/beta*two3Hkin)*x(1);
    //J(1,5) = ((two3*C10-one3*C11) - dg*(two3*C10-one3*C11)/beta*two3Hkin)*x(0) + 
    //  ((two3*C11-one3*C10) - dg*(two3*C11-one3*C10)/beta*two3Hkin)*x(1);
    J(0,5) = (two3*C00-one3*C01)*(1.0-dg/beta*two3Hkin)*x(0) + (two3*C01-one3*C00)*(1.0-dg/beta*two3Hkin)*x(1);
    J(1,5) = (two3*C10-one3*C11)*(1.0-dg/beta*two3Hkin)*x(0) + (two3*C11-one3*C10)*(1.0-dg/beta*two3Hkin)*x(1);
    J(2,5) = (twoG - dg*twoG/beta*two3Hkin)*x(2);
    J(3,5) = (twoG - dg*twoG/beta*two3Hkin)*x(3);
    J(4,5) = (twoG - dg*twoG/beta*two3Hkin)*x(4);

    J(5,0) = (1.0-two3*Hl*dg)*(two3*x(0)-one3*x(1))/q/beta;
    J(5,1) = (1.0-two3*Hl*dg)*(two3*x(1)-one3*x(0))/q/beta;
    J(5,2) = (1.0-two3*Hl*dg)*x(2)/q*2.0/beta;
    J(5,3) = (1.0-two3*Hl*dg)*x(3)/q*2.0/beta;
    J(5,4) = (1.0-two3*Hl*dg)*x(4)/q*2.0/beta;

    J(5,5) = -q*two3Hkin/beta - two3*Hl*q;

    static Matrix invJ(6,6);
    J.Invert(invJ);

    D(0,0) = invJ(0,0)*C00 + invJ(0,1)*C10;
    D(1,0) = invJ(1,0)*C00 + invJ(1,1)*C10;
    D(2,0) = invJ(2,0)*C00 + invJ(2,1)*C10;
    D(3,0) = invJ(3,0)*C00 + invJ(3,1)*C10;
    D(4,0) = invJ(4,0)*C00 + invJ(4,1)*C10;

    D(0,1) = invJ(0,0)*C01 + invJ(0,1)*C11;
    D(1,1) = invJ(1,0)*C01 + invJ(1,1)*C11;
    D(2,1) = invJ(2,0)*C01 + invJ(2,1)*C11;
    D(3,1) = invJ(3,0)*C01 + invJ(3,1)*C11;
    D(4,1) = invJ(4,0)*C01 + invJ(4,1)*C11;

    D(0,2) = invJ(0,2)*G;
    D(1,2) = invJ(1,2)*G;
    D(2,2) = invJ(2,2)*G;
    D(3,2) = invJ(3,2)*G;
    D(4,2) = invJ(4,2)*G;

    D(0,3) = invJ(0,3)*G;
    D(1,3) = invJ(1,3)*G;
    D(2,3) = invJ(2,3)*G;
    D(3,3) = invJ(3,3)*G;
    D(4,3) = invJ(4,3)*G;

    D(0,4) = invJ(0,4)*G;
    D(1,4) = invJ(1,4)*G;
    D(2,4) = invJ(2,4)*G;
    D(3,4) = invJ(3,4)*G;
    D(4,4) = invJ(4,4)*G;
  }

  return D;
}

const Matrix&
J2PlateFibre::getInitialTangent (void)
{
  double G = 0.5*E/(1+nu);
  double C00 = E/(1-nu*nu);
  double C01 = nu*C00;

  D.Zero();
  D(0,0) = C00; D(0,1) = C01;
  D(1,0) = C01; D(1,1) = C00;
  D(2,2) = G;
  D(3,3) = G;
  D(4,4) = G;

  return D;
}

const Vector&
J2PlateFibre::getStress (void)
{
  double twoG = E/(1+nu);
  double G = 0.5*twoG;
  double C00 = E/(1-nu*nu); double C11 = C00;
  double C01 = nu*C00; double C10 = C01;

  sigma(0) = C00*(Tepsilon(0)-epsPn[0]) + C01*(Tepsilon(1)-epsPn[1]);
  sigma(1) = C01*(Tepsilon(0)-epsPn[0]) + C00*(Tepsilon(1)-epsPn[1]);
  sigma(2) = G*(Tepsilon(2)-epsPn[2]);
  sigma(3) = G*(Tepsilon(3)-epsPn[3]);
  sigma(4) = G*(Tepsilon(4)-epsPn[4]);

  /*
  // Get principal stresses
  static Matrix m(3,3);
  m(0,0) = sigma(0);
  m(1,1) = sigma(1);
  m(2,2) = 0.0;
  m(0,1) = m(1,0) = sigma(2);
  m(1,2) = m(2,1) = sigma(3);
  m(0,2) = m(2,0) = sigma(4);  

  static Vector d(3);
  d = LovelyEig(m);

  double p = (d(0)+d(1)+d(2))/3.0;
  */
  double p = (sigma(0)+sigma(1))/3.0;
  double Fy = sigmaY;
  if (p < 0)
    Fy = sigmaYn;
  double Hl = Hiso;                                       // (patched) EC3 plateau: yield capped at sigmaYmax
  if (sigmaYmax > 0.0 && Fy + Hiso*alphan >= sigmaYmax) { Fy = sigmaYmax; Hl = 0.0; }
  if (ecFp > 0.0) { double Kc, Hc; ecHard(alphan, Kc, Hc); Fy = Kc - Hc*alphan; Hl = Hc; }   // (patched) EC curve
  
  static const double one3 = 1.0/3;
  static const double two3 = 2.0*one3;
  static const double root23 = sqrt(two3);

  double two3Hkin = two3*Hkin;

  double xsi[5];
  xsi[0] = sigma(0) - two3Hkin*(2*epsPn[0]+epsPn[1]);
  xsi[1] = sigma(1) - two3Hkin*(2*epsPn[1]+epsPn[0]);
  xsi[2] = sigma(2) - one3*Hkin*epsPn[2];
  xsi[3] = sigma(3) - one3*Hkin*epsPn[3];
  xsi[4] = sigma(4) - one3*Hkin*epsPn[4];

  double q = sqrt(two3*(xsi[0]*xsi[0] + xsi[1]*xsi[1] - xsi[0]*xsi[1]) +
		  2.0*(xsi[2]*xsi[2] + xsi[3]*xsi[3] + xsi[4]*xsi[4]));
  double F = q - root23*(Fy + Hl*alphan);

  if (F < -100*DBL_EPSILON) {
    epsPn1[0] = epsPn[0];
    epsPn1[1] = epsPn[1];
    epsPn1[2] = epsPn[2];
    epsPn1[3] = epsPn[3];
    epsPn1[4] = epsPn[4];
  }
  else {
    // Solve for dg
    double dg = 0.0;
    const double q0 = q;                                    // (patched)
    static Vector R(6);
    static Vector x(6);
    static Matrix J(6,6);
    static Vector dx(6);
    for (int pass = 0; pass < 2; pass++) {                  // (patched) redo on the plateau if the cap is crossed
    dg = 0.0; q = q0;
    if (ecFp > 0.0) { double Kc, Hc; ecHard(alphan, Kc, Hc); Fy = Kc - Hc*alphan; Hl = Hc; }   // (patched)

    x(0) = xsi[0]; R(0) = 0.0;
    x(1) = xsi[1]; R(1) = 0.0;
    x(2) = xsi[2]; R(2) = 0.0;
    x(3) = xsi[3]; R(3) = 0.0;
    x(4) = xsi[4]; R(4) = 0.0;
    x(5) = dg;     R(5) = q - root23*(Fy + Hl*alphan);   // (patched) = F on pass 0
    if (ecFp > 0.0) { ecReturnMap(xsi, C00, C01, C10, C11, twoG, two3Hkin, x, R, dg, q, Fy, Hl); dg_n1 = dg; }   // (patched) bracketed EC return map


    int iter = 0; int maxIter = 25;
    while (iter < maxIter && R.Norm() > 1.0e-10*(fabs(sigmaY)+fabs(sigmaYn)+1.0)) {   // (patched) relative tolerance
      iter++;

      J(0,0) = 1.0 + dg*(two3*C00-one3*C01+two3Hkin); J(0,1) = dg*(two3*C01-one3*C00);
      J(1,0) = dg*(two3*C10-one3*C11); J(1,1) = 1.0 + dg*(two3*C11-one3*C10+two3Hkin);
      J(2,2) = 1.0 + dg*(twoG+two3Hkin);
      J(3,3) = 1.0 + dg*(twoG+two3Hkin);
      J(4,4) = 1.0 + dg*(twoG+two3Hkin);

      J(0,5) = (two3*C00-one3*C01+two3Hkin)*x(0) + (two3*C01-one3*C00)*x(1);
      J(1,5) = (two3*C10-one3*C11)*x(0) + (two3*C11-one3*C10+two3Hkin)*x(1);
      J(2,5) = (twoG+two3Hkin)*x(2);
      J(3,5) = (twoG+two3Hkin)*x(3);
      J(4,5) = (twoG+two3Hkin)*x(4);

      J(5,0) = (1.0-two3*Hl*dg)*(two3*x(0)-one3*x(1))/q;
      J(5,1) = (1.0-two3*Hl*dg)*(two3*x(1)-one3*x(0))/q;
      J(5,2) = (1.0-two3*Hl*dg)*2.0*x(2)/q;
      J(5,3) = (1.0-two3*Hl*dg)*2.0*x(3)/q;
      J(5,4) = (1.0-two3*Hl*dg)*2.0*x(4)/q;

      J(5,5) = -two3*Hl*q;

      J.Solve(R, dx);
      x.addVector(1.0, dx, -1.0);

      dg = x(5);
      dg_n1 = dg;

      q = sqrt(two3*(x(0)*x(0) + x(1)*x(1) - x(0)*x(1)) + 2.0*(x(2)*x(2) + x(3)*x(3) + x(4)*x(4)));

      R(0) = x(0) - xsi[0] + dg*((two3*C00-one3*C01+two3Hkin)*x(0) + (two3*C01-one3*C00)*x(1));
      R(1) = x(1) - xsi[1] + dg*((two3*C10-one3*C11)*x(0) + (two3*C11-one3*C10+two3Hkin)*x(1));
      R(2) = x(2) - xsi[2] + dg*(twoG+two3Hkin)*x(2);
      R(3) = x(3) - xsi[3] + dg*(twoG+two3Hkin)*x(3);
      R(4) = x(4) - xsi[4] + dg*(twoG+two3Hkin)*x(4);
      R(5) = q - root23*(Fy + Hl*(alphan+dg*root23*q));
      if (ecFp > 0.0) { double ac = alphan+dg*root23*q, Kc, Hc; ecHard(ac, Kc, Hc); Fy = Kc - Hc*ac; Hl = Hc; R(5) = q - root23*Kc; }   // (patched)
    }
    if (iter == maxIter) {
      //opserr << "J2PlateFibre::getStress -- maxIter reached " << R.Norm() << endln;
    }

    alphan1 = alphan + dg*root23*q;
    if (pass == 0 && sigmaYmax > 0.0 && Hl > 0.0 && Fy + Hl*alphan1 > sigmaYmax) { Fy = sigmaYmax; Hl = 0.0; continue; }
    break;
    }                                                       // (patched) end pass loop

    epsPn1[0] = epsPn[0] + dg*(two3*x(0)-one3*x(1));
    epsPn1[1] = epsPn[1] + dg*(two3*x(1)-one3*x(0));
    epsPn1[2] = epsPn[2] + dg*2.0*x(2);
    epsPn1[3] = epsPn[3] + dg*2.0*x(3);
    epsPn1[4] = epsPn[4] + dg*2.0*x(4);

    sigma(0) = x(0) + two3Hkin*(2.0*epsPn1[0]+epsPn1[1]);
    sigma(1) = x(1) + two3Hkin*(2.0*epsPn1[1]+epsPn1[0]);
    sigma(2) = x(2) + one3*Hkin*epsPn1[2];
    sigma(3) = x(3) + one3*Hkin*epsPn1[3];
    sigma(4) = x(4) + one3*Hkin*epsPn1[4];
  }

  return sigma;
}

const Vector&
J2PlateFibre::getStrain (void)
{
  return Tepsilon;
}

int
J2PlateFibre::commitState (void)
{
  epsPn[0] = epsPn1[0];
  epsPn[1] = epsPn1[1];
  epsPn[2] = epsPn1[2];
  epsPn[3] = epsPn1[3];
  epsPn[4] = epsPn1[4];

  alphan = alphan1;

  return 0;
}

int
J2PlateFibre::revertToLastCommit (void)
{
  epsPn1[0] = epsPn[0];
  epsPn1[1] = epsPn[1];
  epsPn1[2] = epsPn[2];
  epsPn1[3] = epsPn[3];
  epsPn1[4] = epsPn[4];

  alphan1 = alphan;

  return 0;
}

int
J2PlateFibre::revertToStart (void)
{
  Tepsilon.Zero();

  epsPn[0] = 0.0;
  epsPn[1] = 0.0;
  epsPn[2] = 0.0;
  epsPn[3] = 0.0;
  epsPn[4] = 0.0;

  epsPn1[0] = 0.0;
  epsPn1[1] = 0.0;
  epsPn1[2] = 0.0;
  epsPn1[3] = 0.0;
  epsPn1[4] = 0.0;

  alphan = 0.0;
  alphan1 = 0.0;

  dg_n1 = 0.0;

  if (SHVs != 0)
    SHVs->Zero();

  return 0;
}

NDMaterial*
J2PlateFibre::getCopy (void)
{
  J2PlateFibre *theCopy =
    new J2PlateFibre (this->getTag(), E, nu, sigmaY, Hiso, Hkin, rho, sigmaYn);

  theCopy->epsTh = epsTh;
  theCopy->sigmaYmax = sigmaYmax;   // (patched)
  theCopy->ecFp = ecFp; theCopy->ecFy = ecFy; theCopy->ecFu = ecFu; theCopy->ecDirty = true;   // (patched)
  return theCopy;
}

NDMaterial*
J2PlateFibre::getCopy (const char *type)
{
  if (strcmp(type,this->getType()) == 0)
    return this->getCopy();

  return 0;
}

const char*
J2PlateFibre::getType (void) const
{
  return "PlateFiber";
}

int
J2PlateFibre::getOrder (void) const
{
  return 5;
}

const Vector&
J2PlateFibre::getStressSensitivity(int gradIndex, bool conditional)
{
  sigma(0) = 0.0;
  sigma(1) = 0.0;
  sigma(2) = 0.0;
  sigma(3) = 0.0;
  sigma(4) = 0.0;

  double twoG = E/(1+nu);
  double G = 0.5*twoG;
  double C00 = E/(1-nu*nu); double C11 = C00;
  double C01 = nu*C00; double C10 = C01;

  double dEdh = 0.0;
  double dsigmaYdh = 0.0;
  double dHkindh = 0.0;
  double dHisodh = 0.0;
  double dGdh = 0.0;
  double dC00dh = 0.0;
  double dC01dh = 0.0;

  if (parameterID == 1) { // E
    dEdh = 1.0;
    dGdh = 0.5/(1+nu);
    //double C00 = E/(1-nu*nu);
    //double C01 = nu*C00;
    dC00dh = 1.0/(1-nu*nu);
    dC01dh = nu*dC00dh;
  }
  if (parameterID == 2) { // G (nu)
    dGdh = 1.0;
    dGdh = -0.5*E/(1.0 + 2*nu + nu*nu);
    //double C00 = E/(1-nu*nu);
    //double C01 = nu*C00;
    dC00dh = -E/((1-nu*nu)*(1-nu*nu))*(-2*nu);
    dC01dh = nu*dC00dh + C00;
  }
  if (parameterID == 5) {
    dsigmaYdh = 1.0;
  }
  if (parameterID == 6) {
    dHkindh = 1.0;
  }
  if (parameterID == 7) {
    dHisodh = 1.0;
  }

  double depsPdh[5]; 
  depsPdh[0] = 0.0; 
  depsPdh[1] = 0.0;
  depsPdh[2] = 0.0;
  depsPdh[3] = 0.0;
  depsPdh[4] = 0.0;
  double dalphadh = 0.0;
  if (SHVs != 0) {
    depsPdh[0] = (*SHVs)(0,gradIndex);
    depsPdh[1] = (*SHVs)(1,gradIndex);
    depsPdh[2] = (*SHVs)(2,gradIndex);
    depsPdh[3] = (*SHVs)(3,gradIndex);
    depsPdh[4] = (*SHVs)(4,gradIndex);
    dalphadh = (*SHVs)(5,gradIndex);
  }

  static const double one3 = 1.0/3;
  static const double two3 = 2.0*one3;
  static const double root23 = sqrt(two3);

  double two3Hkin = two3*Hkin;

  double xsi[5];
  xsi[0] = C00*(Tepsilon(0)-epsPn[0]) + C01*(Tepsilon(1)-epsPn[1]);
  xsi[1] = C01*(Tepsilon(0)-epsPn[0]) + C00*(Tepsilon(1)-epsPn[1]);
  xsi[2] = G*(Tepsilon(2)-epsPn[2]);
  xsi[3] = G*(Tepsilon(3)-epsPn[3]);
  xsi[4] = G*(Tepsilon(4)-epsPn[4]);

  xsi[0] -= two3Hkin*(2*epsPn[0]+epsPn[1]); 
  xsi[1] -= two3Hkin*(2*epsPn[1]+epsPn[0]); 
  xsi[2] -= one3*Hkin*epsPn[2]; 
  xsi[3] -= one3*Hkin*epsPn[3]; 
  xsi[4] -= one3*Hkin*epsPn[4];

  double dbetadh[5]; 
  dbetadh[0] = two3*dHkindh*(2*epsPn[0]+epsPn[1]) + two3Hkin*(2*depsPdh[0]+depsPdh[1]);
  dbetadh[1] = two3*dHkindh*(2*epsPn[1]+epsPn[0]) + two3Hkin*(2*depsPdh[1]+depsPdh[0]);
  dbetadh[2] = one3*(dHkindh*epsPn[2] + Hkin*depsPdh[2]);
  dbetadh[3] = one3*(dHkindh*epsPn[3] + Hkin*depsPdh[3]);
  dbetadh[4] = one3*(dHkindh*epsPn[4] + Hkin*depsPdh[4]);

  double dxsidh[5];
  dxsidh[0] = -C00*depsPdh[0] - C01*depsPdh[1] + dC00dh*(Tepsilon(0)-epsPn[0]) + dC01dh*(Tepsilon(1)-epsPn[1]) - dbetadh[0];
  dxsidh[1] = -C01*depsPdh[0] - C00*depsPdh[1] + dC01dh*(Tepsilon(0)-epsPn[0]) + dC00dh*(Tepsilon(1)-epsPn[1]) - dbetadh[1];
  dxsidh[2] = -G*depsPdh[2] + dGdh*(Tepsilon(2)-epsPn[2]) - dbetadh[2];
  dxsidh[3] = -G*depsPdh[3] + dGdh*(Tepsilon(3)-epsPn[3]) - dbetadh[3];
  dxsidh[4] = -G*depsPdh[4] + dGdh*(Tepsilon(4)-epsPn[4]) - dbetadh[4];

  double q = two3*(xsi[0]*xsi[0] + xsi[1]*xsi[1] - xsi[0]*xsi[1]) + 
    2.0*(xsi[2]*xsi[2] + xsi[3]*xsi[3] + xsi[4]*xsi[4]);
  double F = q - root23*(sigmaY + Hiso*alphan1);

  if (F <= -100*DBL_EPSILON) {
    sigma(0) = dC00dh*(Tepsilon(0)-epsPn[0]) + dC01dh*(Tepsilon(1)-epsPn[1]) - C00*depsPdh[0] - C01*depsPdh[1];
    sigma(1) = dC01dh*(Tepsilon(0)-epsPn[0]) + dC00dh*(Tepsilon(1)-epsPn[1]) - C01*depsPdh[0] - C00*depsPdh[1];
    sigma(2) = dGdh*(Tepsilon(2)-epsPn1[2]) - G*depsPdh[2];
    sigma(3) = dGdh*(Tepsilon(3)-epsPn1[3]) - G*depsPdh[3];
    sigma(4) = dGdh*(Tepsilon(4)-epsPn1[4]) - G*depsPdh[4];
  }
  else {
    static Matrix J(6,6);
    static Vector b(6);
    static Vector dx(6);

    double dg = dg_n1;

    J(0,0) = 1.0 + dg*(two3*C00-one3*C01+two3Hkin); J(0,1) = dg*(two3*C01-one3*C00);
    J(1,0) = dg*(two3*C10-one3*C11); J(1,1) = 1.0 + dg*(two3*C11-one3*C10+two3Hkin);
    J(2,2) = 1.0 + dg*(twoG+two3Hkin);
    J(3,3) = 1.0 + dg*(twoG+two3Hkin);
    J(4,4) = 1.0 + dg*(twoG+two3Hkin);

    J(0,5) = (two3*C00-one3*C01+two3Hkin)*xsi[0] + (two3*C01-one3*C00)*xsi[1];
    J(1,5) = (two3*C10-one3*C11)*xsi[0] + (two3*C11-one3*C10+two3Hkin)*xsi[1];
    J(2,5) = (twoG+two3Hkin)*xsi[2];
    J(3,5) = (twoG+two3Hkin)*xsi[3];
    J(4,5) = (twoG+two3Hkin)*xsi[4];

    J(5,0) = (1.0-two3*Hiso*dg)*(two3*xsi[0]-one3*xsi[1])/q;
    J(5,1) = (1.0-two3*Hiso*dg)*(two3*xsi[1]-one3*xsi[0])/q;
    J(5,2) = (1.0-two3*Hiso*dg)*2.0*xsi[2]/q;
    J(5,3) = (1.0-two3*Hiso*dg)*2.0*xsi[3]/q;
    J(5,4) = (1.0-two3*Hiso*dg)*2.0*xsi[4]/q;

    J(5,5) = -two3*Hiso*q;

    J.Solve(b, dx);
  }

  return sigma;
}

int
J2PlateFibre::commitSensitivity(const Vector &depsdh, int gradIndex, int numGrads)
{
  if (SHVs == 0) {
    SHVs = new Matrix(6,numGrads);
  }

  if (gradIndex >= SHVs->noCols()) {
    //opserr << gradIndex << ' ' << SHVs->noCols() << endln;
    return 0;
  }

  double twoG = E/(1+nu);
  double G = 0.5*twoG;
  double C00 = E/(1-nu*nu); double C11 = C00;
  double C01 = nu*C00; double C10 = C01;

  double dEdh = 0.0;
  double dsigmaYdh = 0.0;
  double dHkindh = 0.0;
  double dHisodh = 0.0;
  double dGdh = 0.0;
  double dC00dh = 0.0;
  double dC01dh = 0.0;

  if (parameterID == 1) { // E
    dEdh = 1.0;
    dGdh = 0.5/(1+nu);
    //double C00 = E/(1-nu*nu);
    //double C01 = nu*C00;
    dC00dh = 1.0/(1-nu*nu);
    dC01dh = nu*dC00dh;
  }
  if (parameterID == 2) { // G (nu)
    dGdh = 1.0;
    dGdh = -0.5*E/(1.0 + 2*nu + nu*nu);
    //double C00 = E/(1-nu*nu);
    //double C01 = nu*C00;
    dC00dh = -E/((1-nu*nu)*(1-nu*nu))*(-2*nu);
    dC01dh = nu*dC00dh + C00;
  }
  if (parameterID == 5) {
    dsigmaYdh = 1.0;
  }
  if (parameterID == 6) {
    dHkindh = 1.0;
  }
  if (parameterID == 7) {
    dHisodh = 1.0;
  }

  double depsPdh[5];
  depsPdh[0] = 0.0;
  depsPdh[1] = 0.0;
  depsPdh[2] = 0.0;
  depsPdh[3] = 0.0;
  depsPdh[4] = 0.0;
  double dalphadh = 0.0;
  if (SHVs != 0) {
    depsPdh[0] = (*SHVs)(0,gradIndex);
    depsPdh[1] = (*SHVs)(1,gradIndex);
    depsPdh[2] = (*SHVs)(2,gradIndex);
    depsPdh[3] = (*SHVs)(3,gradIndex);
    depsPdh[4] = (*SHVs)(4,gradIndex);
    dalphadh = (*SHVs)(5,gradIndex);
  }

  static const double one3 = 1.0/3;
  static const double two3 = 2.0*one3;
  static const double root23 = sqrt(two3);

  double two3Hkin = two3*Hkin;

  double xsi[5];
  xsi[0] = C00*(Tepsilon(0)-epsPn[0]) + C01*(Tepsilon(1)-epsPn[1]);
  xsi[1] = C01*(Tepsilon(0)-epsPn[0]) + C00*(Tepsilon(1)-epsPn[1]);
  xsi[2] = G*(Tepsilon(2)-epsPn[2]);
  xsi[3] = G*(Tepsilon(3)-epsPn[3]);
  xsi[4] = G*(Tepsilon(4)-epsPn[4]);

  xsi[0] -= two3Hkin*(2*epsPn[0]+epsPn[1]);
  xsi[1] -= two3Hkin*(2*epsPn[1]+epsPn[0]);
  xsi[2] -= one3*Hkin*epsPn[2];
  xsi[3] -= one3*Hkin*epsPn[3];
  xsi[4] -= one3*Hkin*epsPn[4];

  double q = two3*(xsi[0]*xsi[0] + xsi[1]*xsi[1] - xsi[0]*xsi[1]) +
    2.0*(xsi[2]*xsi[2] + xsi[3]*xsi[3] + xsi[4]*xsi[4]); 
  double F = q - root23*(sigmaY + Hiso*alphan1);

  if (F <= -100*DBL_EPSILON) {
    // Do nothing
  }
  else {
    static Matrix J(6,6);
    static Vector b(6);
    static Vector dx(6);
    
    double dg = dg_n1;

    J(0,0) = 1.0 + dg*(two3*C00-one3*C01+two3Hkin); J(0,1) = dg*(two3*C01-one3*C00);
    J(1,0) = dg*(two3*C10-one3*C11); J(1,1) = 1.0 + dg*(two3*C11-one3*C10+two3Hkin);
    J(2,2) = 1.0 + dg*(twoG+two3Hkin);
    J(3,3) = 1.0 + dg*(twoG+two3Hkin);
    J(4,4) = 1.0 + dg*(twoG+two3Hkin);

    J(0,5) = (two3*C00-one3*C01+two3Hkin)*xsi[0] + (two3*C01-one3*C00)*xsi[1];
    J(1,5) = (two3*C10-one3*C11)*xsi[0] + (two3*C11-one3*C10+two3Hkin)*xsi[1];
    J(2,5) = (twoG+two3Hkin)*xsi[2];
    J(3,5) = (twoG+two3Hkin)*xsi[3];
    J(4,5) = (twoG+two3Hkin)*xsi[4];

    J(5,0) = (1.0-two3*Hiso*dg)*(two3*xsi[0]-one3*xsi[1])/q;
    J(5,1) = (1.0-two3*Hiso*dg)*(two3*xsi[1]-one3*xsi[0])/q;
    J(5,2) = (1.0-two3*Hiso*dg)*2.0*xsi[2]/q;
    J(5,3) = (1.0-two3*Hiso*dg)*2.0*xsi[3]/q;
    J(5,4) = (1.0-two3*Hiso*dg)*2.0*xsi[4]/q;

    J(5,5) = -two3*Hiso*q;
    
    J.Solve(b, dx);
  }

  return 0;
}


int
J2PlateFibre::sendSelf (int commitTag, Channel &theChannel)
{
  int res = 0;

  static Vector data(8+6);
  
  data(0) = this->getTag();
  data(1) = E;
  data(2) = nu;
  data(3) = sigmaY;
  data(4) = Hiso;
  data(5) = Hkin;
  data(6) = epsPn[0];
  data(7) = epsPn[1];
  data(8) = epsPn[2];
  data(9) = epsPn[3];
  data(10) = epsPn[4];
  data(11) = alphan;
  data(12) = rho;
  data(13) = sigmaYn;
  
  res += theChannel.sendVector(this->getDbTag(), commitTag, data);
  if (res < 0) {
    opserr << "J2PlateFibre::sendSelf -- could not send Vector\n";
    return res;
  }

  return res;
}

int
J2PlateFibre::recvSelf (int commitTag, Channel &theChannel, 
				    FEM_ObjectBroker &theBroker)
{
  int res = 0;
  
  static Vector data(8+6);
  
  res += theChannel.recvVector(this->getDbTag(), commitTag, data);
  if (res < 0) {
   opserr << "J2PlateFibre::recvSelf -- could not recv Vector\n";
   return res;
  }
    
  this->setTag((int)data(0));
  E = data(1);
  nu = data(2);
  sigmaY = data(3);
  Hiso = data(4);
  Hkin = data(5);
  epsPn[0] = data(6);
  epsPn[1] = data(7);
  epsPn[2] = data(8);
  epsPn[3] = data(9);
  epsPn[4] = data(10);
  alphan = data(11);
  rho = data(12);
  sigmaYn = data(13);
  
  this->revertToLastCommit();
  
  return res;
}

void
J2PlateFibre::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "J2 Plate Fibre Material Model" << endln;
        s << "\tE:  " << E << endln;
        s << "\tnu:  " << nu << endln;
        s << "\trho:  " << rho << endln;	
        s << "\tsigmaY:  " << sigmaY << endln;
        s << "\tsigmaYn:  " << sigmaYn << endln;	
        s << "\tHiso:  " << Hiso << endln;
        s << "\tHkin:  " << Hkin << endln;
    }

    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t\t{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"J2PlateFibre\", ";
        s << "\"E\": " << E << ", ";
        s << "\"nu\": " << nu << ", ";
        s << "\"rho\": " << rho << ", ";	
        s << "\"fy\": " << sigmaY << ", ";
        s << "\"fyn\": " << sigmaYn << ", ";	
        s << "\"Hiso\": " << Hiso << ", ";
        s << "\"Hkin\": " << Hkin << "}";
    }
}

int
J2PlateFibre::setParameter(const char **argv, int argc,
			    Parameter &param)
{
  if (strcmp(argv[0],"E") == 0) {
    param.setValue(E);
    return param.addObject(1, this);
  }
  else if (strcmp(argv[0],"nu") == 0) {
    param.setValue(nu);
    return param.addObject(2, this);  
  }
  else if (strcmp(argv[0],"rho") == 0) {
    param.setValue(rho);
    return param.addObject(3, this);  
  }  
  else if (strcmp(argv[0],"sigmaY") == 0 || strcmp(argv[0],"fy") == 0 || strcmp(argv[0],"Fy") == 0) {
    param.setValue(sigmaY);
    return param.addObject(5, this);
  }
  else if (strcmp(argv[0],"Hkin") == 0) {
    param.setValue(Hkin);
    return param.addObject(6, this);
  }
  else if (strcmp(argv[0],"Hiso") == 0) {
    param.setValue(Hiso);
    return param.addObject(7, this);
  }
  else if (strcmp(argv[0],"fyMax") == 0 || strcmp(argv[0],"sigmaYmax") == 0) {   // (patched) hardening cap (EC3 plateau)
    param.setValue(sigmaYmax);
    return param.addObject(10, this);
  }
  else if (strcmp(argv[0],"ecFp") == 0 || strcmp(argv[0],"fp") == 0) {   // (patched) EC curve: proportional limit
    param.setValue(ecFp);
    return param.addObject(11, this);
  }
  else if (strcmp(argv[0],"ecFy") == 0) {      // (patched) EC curve: effective yield strength at 2 % strain
    param.setValue(ecFy);
    return param.addObject(12, this);
  }
  else if (strcmp(argv[0],"ecFu") == 0 || strcmp(argv[0],"fu") == 0) {   // (patched) EC curve: ultimate strength (Annex A)
    param.setValue(ecFu);
    return param.addObject(13, this);
  }
  else if (strcmp(argv[0],"epsTh") == 0) {      // (patched) thermal strain
    param.setValue(epsTh);
    return param.addObject(9, this);
  }
  else if (strcmp(argv[0],"sigmaYn") == 0 || strcmp(argv[0],"fyn") == 0 || strcmp(argv[0],"Fyn") == 0) {
    param.setValue(sigmaYn);
    return param.addObject(8, this);
  }  

  return -1;
}

int 
J2PlateFibre::updateParameter(int parameterID, Information &info)
{ 
  switch(parameterID) {
  case 1:
    E = info.theDouble;
    ecDirty = true;                              // (patched) the EC table depends on E
    return 0;
  case 2:
    nu = info.theDouble;
    return 0;
  case 3:
    rho = info.theDouble;
    return 0;    
  case 11:                                       // (patched) EC curve parameters
    ecFp = fabs(info.theDouble); ecDirty = true;
    return 0;
  case 12:
    ecFy = fabs(info.theDouble); ecDirty = true;
    return 0;
  case 13:
    ecFu = fabs(info.theDouble); ecDirty = true;
    return 0;
  case 5:
    sigmaY = info.theDouble;
    return 0;
  case 6:
    Hkin = info.theDouble;
    return 0;
  case 9:
    epsTh = info.theDouble;
    return 0;
  case 10:                                      // (patched)
    sigmaYmax = info.theDouble;
    return 0;
  case 7:
    Hiso = info.theDouble;
    return 0;
  case 8:
    sigmaYn = info.theDouble;
    return 0;    
  default:
    return -1;
  }
}

int
J2PlateFibre::activateParameter(int paramID)
{
  parameterID = paramID;

  return 0;
}


// (patched) EN 1993-1-2 Table 3.1 / Fig. 3.1 curve with Annex A strain hardening (= EN 1994-1-2), written as a
// piecewise-linear isotropic hardening law K(alpha): yield stress vs equivalent plastic strain (engineering values).
void
J2PlateFibre::ecBuild(void)
{
  ecDirty = false; ecN = 0;
  if (ecFp <= 0.0 || E <= 0.0) return;
  const double pi = 3.14159265358979323846;
  double fp = ecFp;
  double fy = (ecFy > fp) ? ecFy : fp;
  double fu = (ecFu > fy) ? ecFu : fy;
  const double ey = 0.02, et = 0.15;
  double ep = fp/E;
  ecA[0] = 0.0; ecK[0] = fp; ecN = 1;
  if (fy > fp*(1.0+1.0e-9) && ep < ey) {          // elliptical branch between the proportional limit and 2 %
    double d = ey - ep, df = fy - fp;
    double den = d*E - 2.0*df;
    if (den < 1.0e-12*E) den = 1.0e-12*E;
    double c = df*df/den;
    double a = sqrt(d*(d + c/E));
    double b = sqrt(c*d*E + c*c);
    const int nEl = 36;
    for (int k = 1; k <= nEl && ecN < EC_NPT-3; k++) {
      double s = 1.0 - cos(0.5*pi*k/nEl);          // points clustered near the proportional limit
      double eps = ep + d*s;
      double r = a*a - (ey-eps)*(ey-eps);
      if (r < 0.0) r = 0.0;
      double sig = fp - c + (b/a)*sqrt(r);
      double alp = eps - sig/E;
      if (alp > ecA[ecN-1] && sig >= ecK[ecN-1]) { ecA[ecN] = alp; ecK[ecN] = sig; ecN++; }
    }
  }
  double alp = ey - fy/E;                           // fy,T at 2 % strain
  if (alp > ecA[ecN-1]) { ecA[ecN] = alp; ecK[ecN] = fy; ecN++; }
  else ecK[ecN-1] = fy;
  if (fu > fy*(1.0+1.0e-9)) {                       // Annex A: linear to fu,T at 4 % strain
    alp = 0.04 - fu/E;
    if (alp > ecA[ecN-1]) { ecA[ecN] = alp; ecK[ecN] = fu; ecN++; }
  }
  double sEnd = (fu > fy) ? fu : fy;                 // plateau to 15 % strain, flat afterwards
  alp = et - sEnd/E;
  if (alp > ecA[ecN-1]) { ecA[ecN] = alp; ecK[ecN] = sEnd; ecN++; }
}

void
J2PlateFibre::ecHard(double alpha, double &K, double &H)
{
  if (ecDirty) this->ecBuild();
  if (ecN <= 0) { K = sigmaY; H = Hiso; return; }
  if (ecN == 1) { K = ecK[0]; H = 0.0; return; }
  if (alpha <= ecA[0]) { K = ecK[0]; H = (ecK[1]-ecK[0])/(ecA[1]-ecA[0]); return; }
  for (int i = 1; i < ecN; i++) {
    if (alpha <= ecA[i]) {
      H = (ecK[i]-ecK[i-1])/(ecA[i]-ecA[i-1]);
      K = ecK[i-1] + H*(alpha-ecA[i-1]);
      return;
    }
  }
  K = ecK[ecN-1]; H = 0.0;
}

// (patched) return map for the piecewise-linear EC hardening law: the trial stress update x(dg) is solved exactly for
// a given plastic multiplier dg and the scalar yield condition f(dg) = q(dg) - sqrt(2/3) K(alpha_n + dg sqrt(2/3) q(dg))
// (monotonically decreasing) is bracketed and solved by the Illinois method. This avoids the Newton iteration
// oscillating between hardening segments for large strain increments. On return x, dg, q are the converged values,
// Fy and Hl the hardening law linearised at the new alpha (for the consistent tangent) and R the residual.
void
J2PlateFibre::ecReturnMap(const double *xsi, double C00, double C01, double C10, double C11, double twoG, double two3Hkin,
                          Vector &x, Vector &R, double &dg, double &q, double &Fy, double &Hl)
{
  static const double one3 = 1.0/3;
  static const double two3 = 2.0*one3;
  static const double root23 = sqrt(two3);
  double xo[5], qo = 0.0, fo = 0.0;
  // stress and yield function for a given dg
  #define EC_EVAL(g) { \
    double a00 = 1.0 + (g)*(two3*C00-one3*C01+two3Hkin), a01 = (g)*(two3*C01-one3*C00); \
    double a10 = (g)*(two3*C10-one3*C11), a11 = 1.0 + (g)*(two3*C11-one3*C10+two3Hkin); \
    double det = a00*a11 - a01*a10; \
    xo[0] = ( a11*xsi[0] - a01*xsi[1])/det; \
    xo[1] = (-a10*xsi[0] + a00*xsi[1])/det; \
    double sd = 1.0 + (g)*(twoG+two3Hkin); \
    xo[2] = xsi[2]/sd; xo[3] = xsi[3]/sd; xo[4] = xsi[4]/sd; \
    qo = sqrt(two3*(xo[0]*xo[0] + xo[1]*xo[1] - xo[0]*xo[1]) + 2.0*(xo[2]*xo[2] + xo[3]*xo[3] + xo[4]*xo[4])); \
    double Kq, Hq; ecHard(alphan + (g)*root23*qo, Kq, Hq); \
    fo = qo - root23*Kq; }

  double tol = 1.0e-12*(ecFy + ecFp + 1.0);
  double gLo = 0.0;
  EC_EVAL(0.0);
  double fLo = fo;
  if (fLo <= tol) { dg = 0.0; q = qo; return; }
  double gHi = 1.0e-15, fHi = fLo;
  int k = 0;
  for (k = 0; k < 400; k++) {                       // bracket the root
    EC_EVAL(gHi);
    fHi = fo;
    if (fHi <= 0.0) break;
    gLo = gHi; fLo = fHi; gHi *= 2.0;
  }
  double g = gHi;
  int side = 0;
  for (k = 0; k < 200; k++) {                       // Illinois (modified regula falsi)
    g = (gLo*fHi - gHi*fLo)/(fHi - fLo);
    EC_EVAL(g);
    if (fabs(fo) <= tol || (gHi - gLo) <= 1.0e-15*gHi) break;
    if (fo > 0.0) { gLo = g; fLo = fo; if (side == 1) fHi *= 0.5; side = 1; }
    else          { gHi = g; fHi = fo; if (side == -1) fLo *= 0.5; side = -1; }
  }
  #undef EC_EVAL
  dg = g; q = qo;
  for (int i = 0; i < 5; i++) { x(i) = xo[i]; R(i) = 0.0; }
  x(5) = dg;
  double ac = alphan + dg*root23*q, Kc, Hc;
  ecHard(ac, Kc, Hc);
  Fy = Kc - Hc*ac; Hl = Hc;
  R(5) = q - root23*Kc;
}
