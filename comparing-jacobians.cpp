/*
 * ViSP, open source Visual Servoing Platform software.
 * Copyright (C) 2005 - 2025 by Inria. All rights reserved.
 *
 * This software is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 * See the file LICENSE.txt at the root directory of this source
 * distribution for additional information about the GNU GPL.
 *
 * For using ViSP with software that can not be combined with the GNU
 * GPL, please contact Inria about acquiring a ViSP Professional
 * Edition License.
 *
 * See https://visp.inria.fr for more information.
 *
 * This software was developed at:
 * Inria Rennes - Bretagne Atlantique
 * Campus Universitaire de Beaulieu
 * 35042 Rennes Cedex
 * France
 *
 * If you have questions regarding the use of this file, please contact
 * Inria at visp@inria.fr
 *
 * This file is provided AS IS with NO WARRANTY OF ANY KIND, INCLUDING THE
 * WARRANTY OF DESIGN, MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE.
 *
 * Description:
 * Simulation of a 2D visual servoing using 4 points with polar
 * coordinates as visual feature.
 */

/*!
  \example servoSimuViper850FourPoints2DCamVelocity.cpp

  \brief Simulation of a 2D visual servoing:

  Simulation of a 2D visual servoing:
  - servo on 4 points with cartesian coordinates,
  - eye-in-hand control law,
  - camera velocities are computed,
  - display internal camera view and an external view.

  Interaction matrix is computed as the mean of the current and desired
  interaction matrix.

*/

#include <visp3/core/vpConfig.h>
#include <visp3/core/vpDebug.h>

#if defined(VISP_HAVE_THREADS) && defined(VISP_HAVE_DISPLAY) \
  && (defined(VISP_HAVE_LAPACK) || defined(VISP_HAVE_EIGEN3) || defined(VISP_HAVE_OPENCV))

// We need to use threading capabilities. Thus on Unix-like
// platforms, the libpthread third-party library need to be
// installed. On Windows, we use the native threading capabilities.

#include <ctime>
#include <stdio.h>
#include <stdlib.h>

#include <visp3/core/vpEigenConversion.h>
#include <visp3/core/vpHomogeneousMatrix.h>
#include <visp3/core/vpIoTools.h>
#include <visp3/core/vpMath.h>
#include <visp3/robot/vpSimulatorViper850.h>

#include <pinocchio/parsers/urdf.hpp>
#include <pinocchio/algorithm/kinematics.hpp>
#include <pinocchio/algorithm/frames.hpp>
#include <pinocchio/algorithm/jacobian.hpp>
#include <pinocchio/spatial/explog.hpp>

#include <chrono>
#include <iostream>
#include <memory>

namespace pin = pinocchio;
using Scalar = double;
using VectorXs = Eigen::VectorXd;
using MatrixXs = Eigen::MatrixXd;
using ConstVectorRef = Eigen::Ref<const VectorXs>;

#ifdef ENABLE_VISP_NAMESPACE
using namespace VISP_NAMESPACE_NAME;
#endif

double compareJacobians(const vpMatrix &eJe_visp, const MatrixXs eJe_eigen)
{
  double error = std::numeric_limits<double>::lowest();
  for (unsigned int r = 0; r < eJe_visp.getRows(); ++r) {
    for (unsigned int c = 0; c < eJe_visp.getCols(); ++c) {
      error = std::max(error, std::abs(eJe_visp[r][c] - eJe_eigen(r, c)));
    }
  }
  return error;
}

/**
 * @brief Convert a translation vector from Eigen format to ViSP format.
 *
 * @param in A translation vector in Eigen format.
 * @return vpTranslationVector A translation vector in ViSP format.
 */
vpTranslationVector eigenVector3dToVpTranslationVector(const Eigen::Vector3d &in)
{
  return vpTranslationVector(in.x(), in.y(), in.z());
}

/**
 * @brief Convert a rotation matrix from Eigen format to ViSP format.
 *
 * @param in A rotation matrix in Eigen format.
 * @return vpRotationMatrix A rotation matrix in ViSP format.
 */
vpRotationMatrix eigenMatrix3dToVpRotationMatrix(const Eigen::Matrix3d &in)
{
  vpRotationMatrix R;
  for (unsigned char r = 0; r <3; ++r) {
    for (unsigned char c = 0; c < 3; ++c) {
      R[r][c] = in(r, c);
    }
  }
  return R;
}

/**
 * @brief Convert a pinocchio::SE3 object into a vpHomogeneousMatrix
 *
 * @param in An homogeneous matrix in Pinocchio format.
 * @param out An homogeneous matrix in ViSP format.
 */
void pinocchioSE3ToVpHomogeneous(const pinocchio::SE3 &in, vpHomogeneousMatrix &out)
{
  const Eigen::Vector3d &t_eig = in.translation();
  vpTranslationVector t = eigenVector3dToVpTranslationVector(t_eig);
  const Eigen::Matrix3d R_eig = in.rotation();
  vpRotationMatrix R = eigenMatrix3dToVpRotationMatrix(R_eig);
  out.buildFrom(t, R);
}

double compare_fMc(const vpHomogeneousMatrix &fMc_visp, const pin::SE3 fMc_eigen)
{
  vpHomogeneousMatrix fMc_eigen_;
  pinocchioSE3ToVpHomogeneous(fMc_eigen, fMc_eigen_);
  double error = std::numeric_limits<double>::lowest();
  for (unsigned int r = 0; r < 3; ++r) {
    for (unsigned int c = 0; c < 4; ++c) {
      error = std::max(error, std::abs(fMc_visp[r][c] - fMc_eigen_[r][c]));
    }
  }
  return error;
}

int main(int argc, const char **argv)
{
#if (VISP_CXX_STANDARD >= VISP_CXX_STANDARD_11)
  std::shared_ptr<vpDisplay> displayInt;
#else
  vpDisplay *displayInt = nullptr;
#endif
  try {
    std::string opt_urdf_path = vpIoTools::createFilePath("urdf", "viper850_sim.urdf");
    std::string opt_effector_frame_name = std::string("tool");
    std::string opt_camera_frame_name = std::string("camera_link");

    // sets the initial camera location
    vpHomogeneousMatrix cMo(-0.05, -0.05, 0.8, vpMath::rad(10), vpMath::rad(10), vpMath::rad(-30));

    // Desired pose
    vpHomogeneousMatrix cdMo(vpHomogeneousMatrix(0.0, 0.0, 0.8, vpMath::rad(0), vpMath::rad(0), vpMath::rad(0)));

    // Declaration of the robot
    vpSimulatorViper850 robot(false);

    // Initialise the robot and especially the camera
    robot.init(vpViper850::TOOL_PTGREY_FLEA2_CAMERA, vpCameraParameters::perspectiveProjWithoutDistortion);
    robot.setRobotState(vpRobot::STATE_VELOCITY_CONTROL);

    // Initialise the object for the display part
    robot.initScene(vpWireFrameSimulator::PLATE, vpWireFrameSimulator::D_STANDARD);

    // Initialise the position of the object relative to the pose of the
    // robot's camera
    robot.initialiseObjectRelativeToCamera(cMo);

    // Set the desired position (for the display part)
    robot.setDesiredCameraPosition(cdMo);

    // ---- Robot model --------------------------------------------------------
    pin::Model model;
    pin::urdf::buildModel(opt_urdf_path, model);
    const pin::FrameIndex effector_fid = model.getFrameId(opt_effector_frame_name);
    const pin::FrameIndex cam_fid = model.getFrameId(opt_camera_frame_name);
    pin::Data data(model);
    const int nq = model.nq, nu = model.nv;

    // ---- Initial state ------------------------------------
    vpColVector q0_visp;
    robot.getPosition(vpRobot::ARTICULAR_FRAME, q0_visp);
    VectorXs q0;
    visp::visp2eigen(q0_visp, q0);
    vpHomogeneousMatrix e_M_c;
    robot.get_eMc(e_M_c);
    vpHomogeneousMatrix f_M_o = robot.get_fMo();

    // velocity box
    VectorXs umax = model.upperVelocityLimit;
    VectorXs qmin = model.lowerPositionLimit;
    VectorXs qmax = model.upperPositionLimit;
    VectorXs q_dot_min = -1. * umax; // rad/s
    VectorXs q_dot_max = umax; // rad/s

    // loop
    int iter = 0;
    int fMc_failure = 0, jac_failure = 0;
    const double jac_thresh = 1e-6, fMc_thresh = 1e-6;
    vpColVector q(nq);
    VectorXs q_eigen(nq);
    vpMatrix eJe;
    robot.get_eJe(eJe);
    MatrixXs eJe_eigen(eJe.getRows(), eJe.getCols());
    while (iter++ < 10000) {
      q_eigen = pin::randomConfiguration(model);
      visp::eigen2visp(q_eigen, q);

      // Getting the Jacobian using the URDF model thanks to Pinocchio
      pin::computeJointJacobians(model, data, q_eigen);   // runs FK for this q
      pin::updateFramePlacement(model, data, cam_fid); // refresh oMf for this q
      pin::getFrameJacobian(model, data, effector_fid, pin::LOCAL, eJe_eigen);

      // Getting the Jacobian thanks to the robot simulated model in ViSP
      robot.get_eJe(q, eJe);

      double error_jac = compareJacobians(eJe, eJe_eigen);
      if (error_jac > jac_thresh) {
        ++jac_failure;
        std::cout << "Jacobian error (" << error_jac << ") > thresh(" << jac_thresh << ")" << std::endl;
        std::cout << "eJe_visp=\n" << eJe << std::endl;
        std::cout << "eJe_eigen=\n" << eJe_eigen << std::endl;
      }

      // get the robot position
      vpHomogeneousMatrix f_M_c = robot.get_fMc(q);
      pin::SE3 fMc_eigen = data.oMf[cam_fid];
      double error_fMc = compare_fMc(f_M_c, fMc_eigen);
      if (error_fMc > fMc_thresh) {
        std::cout << "fMc error (" << error_fMc << ") > thresh(" << fMc_thresh << ")" << std::endl;
        ++fMc_failure;
      }
    }

    std::cout << "Number of times the Jacobians differ more than " << jac_thresh << ": " << jac_failure << std::endl;
    std::cout << "Number of times the fMc differ more than " << fMc_thresh << ": " << fMc_failure << std::endl;
    return EXIT_SUCCESS;
  }
  catch (const vpException &e) {
    std::cout << "Catch a ViSP exception: " << e << std::endl;
#if (VISP_CXX_STANDARD < VISP_CXX_STANDARD_11)
    if (display != nullptr) {
      delete display;
    }
#endif
    return EXIT_FAILURE;
  }
}
#elif !(defined(VISP_HAVE_DISPLAY))
int main()
{
  std::cout << "You do not have X11, or GDI (Graphical Device Interface) of OpenCV functionalities to display images..."
    << std::endl;
  std::cout << "Tip if you are on a unix-like system:" << std::endl;
  std::cout << "- Install X11, configure again ViSP using cmake and build again this example" << std::endl;
  std::cout << "Tip if you are on a windows-like system:" << std::endl;
  std::cout << "- Install GDI, configure again ViSP using cmake and build again this example" << std::endl;
  return EXIT_SUCCESS;
}
#elif !(defined(VISP_HAVE_LAPACK) || defined(VISP_HAVE_EIGEN3) || defined(VISP_HAVE_OPENCV))
int main()
{
  std::cout << "Cannot run this example: install Lapack, Eigen3 or OpenCV" << std::endl;
  return EXIT_SUCCESS;
}
#else
int main()
{
  std::cout << "You do not have threading capabilities" << std::endl;
  std::cout << "Tip:" << std::endl;
  std::cout << "- Install pthread, configure again ViSP using cmake and build again this example" << std::endl;
  return EXIT_SUCCESS;
}
#endif
