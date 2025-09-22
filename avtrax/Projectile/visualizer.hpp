#ifndef VISUALIZER_HPP_
#define VISUALIZER_HPP_

#include <iostream>
#include <stdio.h>
#include <cmath>

#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

#include <Eigen/Dense>

namespace avtrax {
	class visualizer {
	public:
		Eigen::Vector3d C;        // Vector to camera position
		Eigen::Quaterniond q_z;   // Quaternion for rotation about the Z
		Eigen::Quaterniond q_y;   // and y axis
		Eigen::Quaterniond q_t;   // Total rotation quaternion

		double theta;             // Rotation parameters
		double psi;
		int thetaFP;
		int psiFP;

		std::string ident;


		// --------------------------------------------------------------------------
		// Basis Vectors
		// --------------------------------------------------------------------------
		Eigen::Vector3d X_v = Eigen::Vector3d(1, 0, 0);
		Eigen::Vector3d Y_v = Eigen::Vector3d(0, 1, 0);
		Eigen::Vector3d Z_v = Eigen::Vector3d(0, 0, 1);
		

		// --------------------------------------------------------------------------
		// Mat parameters
		// --------------------------------------------------------------------------

		cv::Mat_<cv::Vec<uint8_t, 4>> bg_mat;
		static constexpr unsigned int matx = 1200;
		static constexpr unsigned int maty = 1016;
		double meter_scale;
		Eigen::Vector2i origin_offset = Eigen::Vector2i(500, 600);

	public:
		visualizer(double sigma, double t, double p, std::string nident, double n_meter_scale)
		{
			ident = nident;
			meter_scale = n_meter_scale;
			C << sigma, 0, 0;

			theta = t;
			psi = p;
			q_z.w() = cos(theta / 2); q_z.vec() = Z_v * sin(theta / 2);
			q_y.w() = cos(psi / 2); q_z.vec() = Y_v * sin(psi / 2);
			q_t = q_y * q_z;
			C = q_t*C;
			thetaFP = theta * 100;
			psiFP = psi * 100;

			bg_mat = cv::Mat_<cv::Vec<uint8_t, 4>>(matx, maty);
			bg_mat = cv::Scalar(0, 0, 0, 255);

			cv::namedWindow(ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(ident, bg_mat);

			cv::createTrackbar("theta", ident, &thetaFP, 620);
			cv::createTrackbar("psi", ident, &psiFP, 620);
		}

		std::string give_window_ident() { return ident; }
		
		void draw()
		{
			cv::namedWindow(ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(ident, bg_mat);
		}

		void recalculate_camera_position()
		{
			theta = ((double)thetaFP) / (double)100;
			psi = ((double)psiFP) / (double)100;
		
			C = Eigen::Vector3d(C.norm(), 0, 0);

			q_z.w() = cos(theta / 2); q_z.vec() = Z_v * sin(theta / 2);

			q_y.w() = cos(psi / 2); q_y.vec() = Y_v * sin(psi / 2);
			q_t = q_y * q_z;

			C = q_t * C;
		}

		void draw_vector(Eigen::Vector3d p, cv::Scalar color)
		{
			cv::Point origin(origin_offset.x() + 0 * meter_scale,
							(matx - 1) - origin_offset.y() - 0 * meter_scale );
		
			cv::Point y_end(origin_offset.x() + p.x() * meter_scale,
						   (matx - 1) - origin_offset.y() - p.y() * meter_scale );
			cv::line(bg_mat, origin, y_end, color, 1, cv::LINE_AA);

			/*cv::namedWindow(ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(ident, bg_mat);*/
		}


		void draw_point(Eigen::Vector3d p, cv::Scalar color)
		{
			cv::Point y_end(origin_offset.x() + p.x() * meter_scale,
				(matx - 1) - origin_offset.y() - p.y() * meter_scale);

			cv::drawMarker(bg_mat, y_end, color, cv::MARKER_CROSS, 1);
			/*cv::namedWindow(ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(ident, bg_mat);*/
		}

		void connect_vectors(Eigen::Vector3d p_1, Eigen::Vector3d p_2, cv::Scalar color)
		{
			cv::Point origin(origin_offset.x() + p_1.x() * meter_scale,
				(matx - 1) - origin_offset.y() - p_1.y() * meter_scale);

			cv::Point y_end(origin_offset.x() + p_2.x() * meter_scale,
				(matx - 1) - origin_offset.y() - p_2.y() * meter_scale);
			cv::line(bg_mat, origin, y_end, color, 1, cv::LINE_AA);
		/*	cv::namedWindow(ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(ident, bg_mat);*/
		}

		Eigen::Vector3d recompute_vector(Eigen::Vector3d p)
		{
			
			Eigen::Vector3d v = p;

			Eigen::Vector3d v_derived = q_t * v;
			return v_derived;
		}

		void vector(Eigen::Vector3d position, Eigen::Vector3d v, cv::Scalar color)
		{
			position = recompute_vector(position);
			v = recompute_vector(v);
			connect_vectors(position, v, color);
		}

		void draw_from_source(Eigen::Vector3d p, cv::Scalar color)
		{
			p = recompute_vector(p);
			draw_vector(p, color);
		}

		void point(Eigen::Vector3d p, cv::Scalar color)
		{
			p = recompute_vector(p);
			draw_point(p, color);
		}

		void connect(Eigen::Vector3d p_1, Eigen::Vector3d p_2, cv::Scalar color)
		{
			//p_1 = recompute_vector(p_1);
			//p_2 = recompute_vector(p_2);
			connect_vectors(p_1, p_2, color);
		}

		void project(Eigen::Vector3d p_1, Eigen::Vector3d p_2, double psi, double theta, double r, cv::Scalar color)
		{
			// Produce the vector defining the camera position as specificied by the spherical coordinate
			// system triplet [psi, theta, r]

			Eigen::Vector3d C = Z_v * r;

			Eigen::Vector3d X_p = X_v;
			Eigen::Vector3d Y_p = Y_v;

			Eigen::Quaterniond Q_Y; Q_Y.w() = cos(psi / 2); Q_Y.vec() = Y_p * sin(psi / 2);

			X_p = Q_Y * X_p;
			C = Q_Y * C;

			Eigen::Quaterniond Q_X; Q_X.w() = cos(theta / 2); Q_X.vec() = X_p * sin(psi / 2);

			Y_p = Q_X * Y_p;
			C = Q_X * C;

		
			// End offset of both perspective vector and bases; begin drawing
			// ---------------------------------------------------------------------------------------------

			// C + v = p
			// p - C = v

			// Offset vectors
			Eigen::Vector3d v_1 = p_1 - C;
			Eigen::Vector3d v_2 = p_2 - C;

			// Projections thereof onto offset bases
			Eigen::Vector3d v_1_X_p_projection = (v_1.dot(X_p)) * X_p;
			Eigen::Vector3d v_1_Y_p_projection = (v_1.dot(Y_p)) * Y_p;

			Eigen::Vector3d v_2_X_p_projection = (v_2.dot(X_p)) * X_p;
			Eigen::Vector3d v_2_Y_p_projection = (v_2.dot(Y_p)) * Y_p;

			// Points upon target Mat
			cv::Point origin_1(origin_offset.x() + v_1.dot(X_p) * meter_scale,
				  (matx - 1) - origin_offset.y() - v_1.dot(Y_p) * meter_scale);

			cv::Point origin_2(origin_offset.x() + (int)v_2.dot(X_p) * meter_scale,
				  (matx - 1) - origin_offset.y() - (int)v_2.dot(Y_p) * meter_scale);

			// Draw
			cv::line(bg_mat, origin_1, origin_2, color, 1, cv::LINE_AA);
		}

		void project_point(Eigen::Vector3d p, double psi, double theta, double r, cv::Scalar color)
		{
			project(p, p, psi, theta, r, color);
		}


		void clear()
		{
			bg_mat = cv::Scalar(0, 0, 0, 255);
		}

	
	};
};
#endif VISUALIZER_HPP_