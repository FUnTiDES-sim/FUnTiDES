#ifndef FUNTIDES_MODEL_MESH_IMPL_COMMON_INCLUDE_ELASTICITY_UTILS_H_
#define FUNTIDES_MODEL_MESH_IMPL_COMMON_INCLUDE_ELASTICITY_UTILS_H_
#include <data_type.h>

/**
 * @brief Computes the isotropic Lame parameters from wave speeds and density.
 * @tparam FloatType Floating-point type of the inputs and outputs.
 * @param[in] vp P-wave speed.
 * @param[in] vs S-wave speed.
 * @param[in] rho Density.
 * @param[out] lambda First Lame parameter, rho * (vp^2 - 2 vs^2).
 * @param[out] mu Shear modulus, rho * vs^2.
 * @todo VERIFY: units of vp, vs and rho (m/s and kg/m^3 assumed).
 */
template <typename FloatType>
PROXY_HOST_DEVICE void computeIsotropicCoefficients(FloatType vp, FloatType vs, FloatType rho, FloatType& lambda,
                                                    FloatType& mu) {
  mu = rho * vs * vs;
  lambda = rho * (vp * vp - FloatType(2.0) * vs * vs);
}

/**
 * @brief Builds the isotropic elasticity tensor in Voigt notation.
 * @tparam FloatType Floating-point type of the tensor.
 * @param[in] lambda First Lame parameter.
 * @param[in] mu Shear modulus.
 * @param[out] C Symmetric 6x6 tensor, fully overwritten.
 * @todo VERIFY: Voigt component order (0=xx, 1=yy, 2=zz, 3=yz, 4=xz, 5=xy assumed).
 */
template <typename FloatType>
PROXY_HOST_DEVICE void buildIsotropicTensor(FloatType lambda, FloatType mu, FloatType C[6][6]) {
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++) C[i][j] = FloatType(0.0);

  FloatType const lambda_plus_2mu = lambda + FloatType(2.0) * mu;
  C[0][0] = lambda_plus_2mu;
  C[1][1] = lambda_plus_2mu;
  C[2][2] = lambda_plus_2mu;
  C[3][3] = mu;
  C[4][4] = mu;
  C[5][5] = mu;

  C[0][1] = lambda;
  C[1][0] = lambda;
  C[0][2] = lambda;
  C[2][0] = lambda;
  C[1][2] = lambda;
  C[2][1] = lambda;
}

/**
 * @brief Computes the independent stiffness coefficients of a VTI medium (symmetry axis not rotated).
 * @tparam FloatType Floating-point type of the inputs and outputs.
 * @param[in] vp Vertical P-wave speed.
 * @param[in] vs Vertical S-wave speed.
 * @param[in] rho Density.
 * @param[in] delta Thomsen parameter delta (dimensionless).
 * @param[in] epsilon Thomsen parameter epsilon (dimensionless).
 * @param[in] gamma Thomsen parameter gamma (dimensionless).
 * @param[out] c11 Coefficient c11.
 * @param[out] c12 Coefficient c12, c11 - 2 c66.
 * @param[out] c13 Coefficient c13.
 * @param[out] c33 Coefficient c33, rho * vp^2.
 * @param[out] c44 Coefficient c44, rho * vs^2.
 * @param[out] c66 Coefficient c66.
 * @todo VERIFY: units of vp, vs and rho (m/s and kg/m^3 assumed).
 */
template <typename FloatType>
PROXY_HOST_DEVICE void computeVTICoefficients(FloatType vp, FloatType vs, FloatType rho, FloatType delta,
                                              FloatType epsilon, FloatType gamma, FloatType& c11, FloatType& c12,
                                              FloatType& c13, FloatType& c33, FloatType& c44, FloatType& c66) {
  FloatType const rho_vp2 = rho * vp * vp;
  FloatType const rho_vs2 = rho * vs * vs;

  c33 = rho_vp2;
  c44 = rho_vs2;
  c11 = rho_vp2 * (FloatType(1.0) + FloatType(2.0) * epsilon);
  c66 = rho_vs2 * (FloatType(1.0) + FloatType(2.0) * gamma);

  FloatType const vp2_vs2 = vp * vp - vs * vs;
  FloatType const sqrt_arg = vp2_vs2 * vp2_vs2 + FloatType(2.0) * vp * vp * delta * vp2_vs2;
  c13 = rho * std::sqrt(sqrt_arg) - rho_vs2;
  c12 = c11 - FloatType(2.0) * c66;
}

/**
 * @brief Builds the VTI elasticity tensor in Voigt notation (symmetry axis not rotated).
 * @tparam FloatType Floating-point type of the tensor.
 * @param[in] c11 Coefficient c11.
 * @param[in] c12 Coefficient c12.
 * @param[in] c13 Coefficient c13.
 * @param[in] c33 Coefficient c33.
 * @param[in] c44 Coefficient c44.
 * @param[in] c66 Coefficient c66.
 * @param[out] C Symmetric 6x6 tensor, fully overwritten.
 * @todo VERIFY: Voigt component order (0=xx, 1=yy, 2=zz, 3=yz, 4=xz, 5=xy assumed).
 */
template <typename FloatType>
PROXY_HOST_DEVICE void buildVTITensor(FloatType c11, FloatType c12, FloatType c13, FloatType c33, FloatType c44,
                                      FloatType c66, FloatType C[6][6]) {
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++) C[i][j] = FloatType(0.0);

  C[0][0] = c11;
  C[1][1] = c11;
  C[2][2] = c33;
  C[0][1] = c12;
  C[1][0] = c12;
  C[0][2] = c13;
  C[2][0] = c13;
  C[1][2] = c13;
  C[2][1] = c13;
  C[3][3] = c44;
  C[4][4] = c44;
  C[5][5] = c66;
}

/**
 * @brief Builds the stress Bond matrix M of the rotation taking the z axis to the TTI symmetry axis.
 * @tparam FloatType Floating-point type of the angles and of the matrix.
 * @param[in] theta Tilt angle, in degrees.
 * @param[in] phi Azimuth angle, in degrees.
 * @param[out] M 6x6 matrix, fully overwritten; C_TTI = M * C_VTI * M^T.
 *
 * The symmetry axis is (sin(theta)cos(phi), sin(theta)sin(phi), cos(theta)) and the Voigt
 * order is 0=xx, 1=yy, 2=zz, 3=yz, 4=xz, 5=xy. M^T maps engineering strains to the symmetry frame.
 */
template <typename FloatType>
PROXY_HOST_DEVICE void buildStressBondMatrix(FloatType theta, FloatType phi, FloatType M[6][6]) {
  constexpr FloatType PI = FloatType(3.14159265358979323846);
  FloatType theta_rad = theta * PI / FloatType(180.0);
  FloatType phi_rad = phi * PI / FloatType(180.0);

  FloatType ctheta = std::cos(theta_rad);
  FloatType stheta = std::sin(theta_rad);
  FloatType cphi = std::cos(phi_rad);
  FloatType sphi = std::sin(phi_rad);

  // Built as a braced initializer: same values as nine separate assignments,
  // but a single-construction AST (nvc++ 23.1's backend chokes on the split
  // form once the #418 kernels inline this function).
  const FloatType R[3][3] = {
      {ctheta * cphi, -sphi, stheta * cphi}, {ctheta * sphi, cphi, stheta * sphi}, {-stheta, 0.0, ctheta}};

  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++) M[i][j] = FloatType(0.0);
  M[0][0] = R[0][0] * R[0][0];
  M[0][1] = R[0][1] * R[0][1];
  M[0][2] = R[0][2] * R[0][2];
  M[1][0] = R[1][0] * R[1][0];
  M[1][1] = R[1][1] * R[1][1];
  M[1][2] = R[1][2] * R[1][2];
  M[2][0] = R[2][0] * R[2][0];
  M[2][1] = R[2][1] * R[2][1];
  M[2][2] = R[2][2] * R[2][2];
  // The product M * C * M^T calls for the Bond matrix that transforms stress,
  // so the factors of two belong in the upper right block. Putting them in the
  // lower left instead builds the strain Bond matrix, whose inverse transpose
  // is the one wanted here.
  M[0][3] = 2.0 * R[0][1] * R[0][2];
  M[0][4] = 2.0 * R[0][0] * R[0][2];
  M[0][5] = 2.0 * R[0][0] * R[0][1];
  M[1][3] = 2.0 * R[1][1] * R[1][2];
  M[1][4] = 2.0 * R[1][0] * R[1][2];
  M[1][5] = 2.0 * R[1][0] * R[1][1];
  M[2][3] = 2.0 * R[2][1] * R[2][2];
  M[2][4] = 2.0 * R[2][0] * R[2][2];
  M[2][5] = 2.0 * R[2][0] * R[2][1];
  M[3][0] = R[1][0] * R[2][0];
  M[3][1] = R[1][1] * R[2][1];
  M[3][2] = R[1][2] * R[2][2];
  M[3][3] = R[1][1] * R[2][2] + R[1][2] * R[2][1];
  M[3][4] = R[1][0] * R[2][2] + R[1][2] * R[2][0];
  M[3][5] = R[1][0] * R[2][1] + R[1][1] * R[2][0];
  M[4][0] = R[0][0] * R[2][0];
  M[4][1] = R[0][1] * R[2][1];
  M[4][2] = R[0][2] * R[2][2];
  M[4][3] = R[0][1] * R[2][2] + R[0][2] * R[2][1];
  M[4][4] = R[0][0] * R[2][2] + R[0][2] * R[2][0];
  M[4][5] = R[0][0] * R[2][1] + R[0][1] * R[2][0];
  M[5][0] = R[0][0] * R[1][0];
  M[5][1] = R[0][1] * R[1][1];
  M[5][2] = R[0][2] * R[1][2];
  M[5][3] = R[0][1] * R[1][2] + R[0][2] * R[1][1];
  M[5][4] = R[0][0] * R[1][2] + R[0][2] * R[1][0];
  M[5][5] = R[0][0] * R[1][1] + R[0][1] * R[1][0];
}

/**
 * @brief Computes the full TTI elasticity tensor: a VTI tensor rotated by the tilt angles.
 * @tparam FloatType Floating-point type of the inputs and outputs.
 * @param[in] vp Vertical P-wave speed.
 * @param[in] vs Vertical S-wave speed.
 * @param[in] rho Density.
 * @param[in] delta Thomsen parameter delta (dimensionless).
 * @param[in] epsilon Thomsen parameter epsilon (dimensionless).
 * @param[in] gamma Thomsen parameter gamma (dimensionless).
 * @param[in] theta Tilt angle, in degrees.
 * @param[in] phi Azimuth angle, in degrees.
 * @param[out] CTTI Symmetric 6x6 tensor in Voigt notation, fully overwritten.
 *
 * The symmetry axis is (sin(theta)cos(phi), sin(theta)sin(phi), cos(theta)) and the Voigt
 * order is 0=xx, 1=yy, 2=zz, 3=yz, 4=xz, 5=xy.
 * @todo VERIFY: units of vp, vs and rho (m/s and kg/m^3 assumed).
 */
template <typename FloatType>
PROXY_HOST_DEVICE void computeCTensor(FloatType vp, FloatType vs, FloatType rho, FloatType delta, FloatType epsilon,
                                      FloatType gamma, FloatType theta, FloatType phi, FloatType CTTI[6][6]) {
  FloatType CVTI[6][6] = {0.0};
  CVTI[0][0] = rho * vp * vp * (1.0 + 2.0 * epsilon);
  CVTI[1][1] = CVTI[0][0];
  CVTI[2][2] = rho * vp * vp;
  CVTI[3][3] = rho * vs * vs;
  CVTI[4][4] = CVTI[3][3];
  CVTI[5][5] = rho * vs * vs * (1.0 + 2.0 * gamma);
  CVTI[0][1] = CVTI[0][0] - 2.0 * CVTI[5][5];
  CVTI[1][0] = CVTI[0][1];

  FloatType vp2 = vp * vp;
  FloatType vs2 = vs * vs;
  FloatType diff = vp2 - vs2;
  CVTI[0][2] = rho * std::sqrt(diff * diff + 2.0 * vp2 * delta * diff) - rho * vs2;
  CVTI[1][2] = CVTI[0][2];
  CVTI[2][0] = CVTI[0][2];
  CVTI[2][1] = CVTI[0][2];

  FloatType M[6][6];
  buildStressBondMatrix(theta, phi, M);

  FloatType temp[6][6] = {0.0};
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      for (int k = 0; k < 6; k++) temp[i][j] += M[i][k] * CVTI[k][j];

  for (int i = 0; i < 6; i++)
    for (int j = i; j < 6; j++) {
      CTTI[i][j] = 0.0;
      for (int k = 0; k < 6; k++) CTTI[i][j] += temp[i][k] * M[j][k];
      if (i != j) CTTI[j][i] = CTTI[i][j];
    }
}

/**
 * @brief Sensitivities of the strain energy density ea^T C ef to vp, vs and rho, C as in computeCTensor().
 * @tparam FloatType Floating-point type of the inputs and outputs.
 * @param[in] vp,vs,rho,delta,epsilon,gamma,theta,phi Same parameters and conventions as computeCTensor().
 * @param[in] ea,ef Engineering strains in Voigt order (xx, yy, zz, 2yz, 2xz, 2xy).
 * @param[out] s s[0] = d/dvp, s[1] = d/dvs, s[2] = d/drho of ea^T C ef; delta, epsilon, gamma
 *             and the angles are held fixed.
 *
 * C = M C_VTI M^T, so ea^T C ef = (M^T ea)^T C_VTI (M^T ef): the strains are rotated to the
 * symmetry frame once and the six VTI coefficients are differentiated analytically.
 */
template <typename FloatType>
PROXY_HOST_DEVICE void computeTtiStrainSensitivities(FloatType vp, FloatType vs, FloatType rho, FloatType delta,
                                                     FloatType epsilon, FloatType gamma, FloatType theta, FloatType phi,
                                                     const FloatType ea[6], const FloatType ef[6], FloatType s[3]) {
  FloatType M[6][6];
  buildStressBondMatrix(theta, phi, M);
  FloatType a[6], f[6];
  for (int i = 0; i < 6; i++) {
    a[i] = FloatType(0.0);
    f[i] = FloatType(0.0);
    for (int k = 0; k < 6; k++) {
      a[i] += M[k][i] * ea[k];
      f[i] += M[k][i] * ef[k];
    }
  }

  // ea^T C_VTI ef = c11 b11 + c12 b12 + c13 b13 + c33 b33 + c44 b44 + c66 b66
  FloatType const b11 = a[0] * f[0] + a[1] * f[1];
  FloatType const b12 = a[0] * f[1] + a[1] * f[0];
  FloatType const b13 = a[0] * f[2] + a[2] * f[0] + a[1] * f[2] + a[2] * f[1];
  FloatType const b33 = a[2] * f[2];
  FloatType const b44 = a[3] * f[3] + a[4] * f[4];
  FloatType const b66 = a[5] * f[5];

  FloatType const one = FloatType(1.0);
  FloatType const two = FloatType(2.0);
  FloatType const vp2 = vp * vp;
  FloatType const vs2 = vs * vs;
  FloatType const e1 = one + two * epsilon;
  FloatType const g1 = one + two * gamma;

  // c33 = rho vp^2, c11 = c33 (1 + 2 eps), c44 = rho vs^2, c66 = c44 (1 + 2 gamma), c12 = c11 - 2 c66
  FloatType const dc33[3] = {two * rho * vp, FloatType(0.0), vp2};
  FloatType const dc44[3] = {FloatType(0.0), two * rho * vs, vs2};
  FloatType dc11[3], dc66[3], dc12[3], dc13[3];
  for (int m = 0; m < 3; m++) {
    dc11[m] = dc33[m] * e1;
    dc66[m] = dc44[m] * g1;
    dc12[m] = dc11[m] - two * dc66[m];
  }

  // c13 = rho sqrt(S) - rho vs^2, S = D^2 + 2 delta vp^2 D, D = vp^2 - vs^2
  FloatType const D = vp2 - vs2;
  FloatType const S = D * D + two * delta * vp2 * D;
  FloatType const r = S > FloatType(0.0) ? std::sqrt(S) : FloatType(0.0);
  if (r > FloatType(0.0)) {
    dc13[0] = two * rho * vp * (D * (one + delta) + delta * vp2) / r;
    dc13[1] = -two * rho * vs * (D + delta * vp2) / r - two * rho * vs;
  } else {
    dc13[0] = FloatType(0.0);
    dc13[1] = -two * rho * vs;
  }
  dc13[2] = r - vs2;

  for (int m = 0; m < 3; m++)
    s[m] = dc11[m] * b11 + dc12[m] * b12 + dc13[m] * b13 + dc33[m] * b33 + dc44[m] * b44 + dc66[m] * b66;
}
#endif  // FUNTIDES_MODEL_MESH_IMPL_COMMON_INCLUDE_ELASTICITY_UTILS_H_
