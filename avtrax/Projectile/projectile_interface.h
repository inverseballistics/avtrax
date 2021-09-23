#ifndef PROJECTILE_INTERFACE_H
#define PROJECTILE_INTERFACE_H

// ----------------------------------------------------------------------------
// System utilities
// ----------------------------------------------------------------------------
#include <iostream>
#include <stdio.h>
#include <cmath>
#include <thread>

// ----------------------------------------------------------------------------
// OpenCV
// ----------------------------------------------------------------------------
#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

// ----------------------------------------------------------------------------
// Eigen
// ----------------------------------------------------------------------------
#include <Eigen/Dense>

// ----------------------------------------------------------------------------
// Internal software utilities
// ----------------------------------------------------------------------------

#include "visualizer.hpp"


namespace avtrax {

	struct component_interface {
		virtual component_interface* superordinate;
		virtual std::vector<component_interface*> subordinates;
		virtual std::string ident;
		virtual std::map<std::string, std::size> recordable_variables;

		virtual Eigen::Vector3d compute_force() = 0;
	};

	struct projectile_interface {
		virtual double mass;				    // Kilograms
		virtual Eigen::Vector3d velocity;		// Velocity
		virtual Eigen::Vector3d p;				// Position
		virtual Eigen::Quaterniond attitude;    // Cumulative rotations of basis vectors
		virtual Eigen::Vector3d omega;			// Angular velocity -- expressed in vehicle frame
		
		virtual Eigen::Vector3d calculate_force_sum() = 0;
		virtual Eigen::Vector3d record_variables() = 0;

	};
}

#endif