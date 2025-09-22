#ifndef INTEGRATOR_HPP_
#define INTEGRATOR_HPP_

#include <iostream>
#include <stdio.h>
#include <cmath>
#include <thread>

#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

#include "visualizer.hpp"

#include "flight_report.h"

#include <Eigen/Dense>
#include "../Utilities/DBG.h"


namespace avtrax {

	struct _LAMBDA_vector {
		double mass;
		double C_L;
		double C_D;
		double rho;
	};

	class integrator {
	private:


		Eigen::Vector3d velocity;		// Velocity
		Eigen::Vector3d p;				// Position
		Eigen::Quaterniond attitude;    // Cumulative rotations of basis vectors
		Eigen::Vector3d omega;			// Angular velocity -- expressed in vehicle frame
		double time;					// Equivalent to t_n -- see definition document

		
		
		cv::Mat_<cv::Vec<uint8_t, 4>> test_mat;
		static constexpr unsigned int tmatx = 1200;
		static constexpr unsigned int tmaty = 1200;

		// ----------------------------------------------------------------------------
		// Variables specific to a single iteration round -- i.e., these are reset at 
		// the beginning of each iteration. These facilitate the estimation of 
		// position and orientation within the context of the subordinate RK slope 
		// estimation steps.
		// ----------------------------------------------------------------------------
	    double          H_;					 // Time &
		Eigen::Vector3d P_;                  // Position at the beginning of each iteration                    
		

		// ----------------------------------------------------------------------------
		// End ephemeral variables
		// ----------------------------------------------------------------------------


		// ----------------------------------------------------------------------------
		// Projectile geometry
		// ----------------------------------------------------------------------------

		static constexpr double BT_radius = (double)1/(double)36;
		static constexpr double BT_length = ((double)1 / (double)36) * 25.0;
		static constexpr double FIN_L = ((double)1/ (double)36) * 3.0;
		static constexpr double FIN_H = ((double)1/ (double)36) * 2.0;
		static constexpr double N_FIN = (double)4;
		Eigen::Vector3d P_CG = Eigen::Vector3d((-(BT_length / 2) + FIN_L), 0, 0);
		//const double A = 0.0576431;				// Frontal cross-sectional area
		const double A = BT_radius * BT_radius * M_PI; 

		// ----------------------------------------------------------------------------
		// Latent variables, The preeminent data of our integrator
		// 
		// The heart is desperately wicked and deceitful above all things:
		// Who can know it?
		//			-- Jeremiah 17:9
		// 
		// Our heart is restless until it rests in You
		//			-- Saint Augustine
		// 
		// ----------------------------------------------------------------------------
		double rho = 1.2;		// Atmospheric flow density, kg/m^3
		double C_L = 0.112;	    // Fin coefficient of lift
		double C_d = 0.012;     // Drag coeccicient
		double mass = 0.3;		// Kilograms
		

		// Basis of vehicle reference frame
		Eigen::Vector3d X_v = Eigen::Vector3d(1, 0, 0);
		Eigen::Vector3d Y_v = Eigen::Vector3d(0, 1, 0);
		Eigen::Vector3d Z_v = Eigen::Vector3d(0, 0, 1);

		// ----------------------------------------------------------------------------
		// End vehicle geometry
		// ----------------------------------------------------------------------------

		static constexpr double M_PI = (double)52163 / (double)16604;
		static constexpr double meter_scale = 2;
		static constexpr double h{ 0.3 };

		// Visualization perspective for the trajectory, spherical coordinates
		static constexpr double wvis_psi = 0.2;
		static constexpr double wvis_theta = 0.5;
		static constexpr double wvis_r = 500;

		avtrax::visualizer* Visualizer;
		avtrax::visualizer* wvis;

	public:
		integrator(avtrax::_LAMBDA_vector stokhos) : time(0)
		{
			velocity << 0.1, 20, 0.1;
			p << 0, 1, 0;
			
			omega << 0, 0, 0;

			H_ = 0;

			test_mat = cv::Mat_<cv::Vec<uint8_t, 4>>(tmatx, tmaty);
			test_mat = cv::Scalar(0, 0, 0, 255);

			Visualizer = new avtrax::visualizer(30, 0.9, 0.9, "Visualization", 600);
			wvis = new avtrax::visualizer(30, 0.9, 0.9, "World", 1);

	
			double theta_p = 0.0;
			double theta_y = 1.5;
			double theta_r = 0.9;

			//Orbital inclination
			Eigen::Quaterniond q_orbit; q_orbit.w() = cos(0.4986 / 2); q_orbit.vec() = Y_v * sin(0.4986 / 2);
			velocity = q_orbit * velocity;

			// Offset from the reference frame by pi/2 about the Z axis
			Eigen::Quaterniond q_o; q_o.w() = cos(3.14159 / 4); q_o.vec() = X_v * sin(3.14159 / 4);

			Eigen::Quaterniond q_y; q_y.w() = cos(theta_p / 2); q_y.vec() = Y_v * sin(theta_p / 2);
			Eigen::Quaterniond q_z; q_z.w() = cos(theta_y / 2); q_z.vec() = Z_v * sin(theta_y / 2);
			Eigen::Quaterniond q_x; q_x.w() = cos(theta_r / 2); q_x.vec() = X_v * sin(theta_r / 2);

			attitude = q_x * q_z * q_y;

			set_LVs(stokhos);
		}

		void set_LVs(avtrax::_LAMBDA_vector stokhos) {
			this->mass = stokhos.mass;
			this->C_d = stokhos.C_D;
			this->C_L = stokhos.C_L;
			this->rho = stokhos.rho;
		}

		void draw_scales()
		{
			static const Eigen::Vector2i surface_origin_offset(500, 400);
			static constexpr uint32_t scale_offset = 50;
			static constexpr uint32_t post_height = 10;
			static constexpr uint32_t font_height = 10;
			static constexpr uint32_t jump = 100;

			cv::Point start(scale_offset, tmatx - scale_offset);
			cv::Point end(tmaty - scale_offset, tmatx - scale_offset);
			cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
			end = start;
			end.y -= post_height;

			while(1) {
				double px = (start.x - surface_origin_offset.x()) / meter_scale;
				double py = (double)(surface_origin_offset.y() - scale_offset) / -meter_scale;
				
				cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
				cv::Point meter_end = start;
				meter_end.y = scale_offset;
				cv::line(test_mat, start, meter_end, cv::Scalar(20, 20, 20, 255));

				cv::Point font_origin = cv::Point(start.x, start.y+post_height+font_height);
				owj::draw_floating_point(&test_mat, px, font_origin, font_height);

				start.x += jump;
				end.x += jump;
				if (start.x > tmatx) break;
			}

			start = cv::Point(scale_offset, tmatx - scale_offset);
			end = cv::Point(scale_offset, 0);
			cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);

			end = start;
			end.x += post_height;

			cv::Rect vertical_scale_region(scale_offset - post_height - font_height, 0,
										   post_height + font_height, tmatx - scale_offset);
		
			cv::Mat vertical_scale(test_mat, vertical_scale_region);
			cv::rotate(vertical_scale, vertical_scale, cv::ROTATE_90_COUNTERCLOCKWISE);

			while (1) {
				
				double px = (start.x - surface_origin_offset.x()) / meter_scale;
				double py = ((double)((start.y - (int)tmatx) + (int)surface_origin_offset.y()) ) / (-meter_scale);
				
				cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
				cv::Point font_origin(start.y, (vertical_scale.rows - (font_height / 2)));
				owj::draw_floating_point(&vertical_scale, py, font_origin, font_height);

				cv::Point meter_end = start;
				meter_end.x = tmatx - (scale_offset);
				cv::line(test_mat, start, meter_end, cv::Scalar(20, 20, 20, 255));

				DBGLN("Formula before division: %f", (double)((start.y - (int)tmatx) + (int)surface_origin_offset.y()) );
				//DBGLN("py: %f / start.y: %i", p, start.y);

				start.y -= jump;
				end.y -= jump;

				if (start.y < 0) break;
			}

			cv::rotate(vertical_scale, vertical_scale, cv::ROTATE_90_CLOCKWISE);
			vertical_scale.copyTo(cv::Mat(test_mat, vertical_scale_region));
		}

		void draw_earth()
		{
			static constexpr unsigned lat_divisions = 100;
			static constexpr unsigned long_divisions = 100;
				
			static const long double r = 6.37100 * pow(10, 6);
			const Eigen::Vector3d R(0, -r, 0);
			wvis->vector(Eigen::Vector3d(0, 0, 0), R, cv::Scalar(200, 20, 0));

			wvis->vector(R, R + X_v * 900000, cv::Scalar(0, 0, 255));
			wvis->vector(R, R + Y_v * 900000, cv::Scalar(0, 255, 0));
			wvis->vector(R, R + Z_v * 900000, cv::Scalar(255, 0, 0));

			for (unsigned i = 1; i <= lat_divisions; i++) {
				double theta_latitude = (3.14159 / lat_divisions) * i;
				Eigen::Quaterniond q_x; q_x.w() = cos(theta_latitude / 2); q_x.vec() = X_v * sin(theta_latitude / 2);

				for (unsigned j = 0; j < long_divisions; j++) {
					double theta_long = (3.15159 / long_divisions) * j;
					Eigen::Quaterniond q_z; q_z.w() = cos(theta_long / 2); q_z.vec() = Z_v * sin(theta_long / 2);


					Eigen::Vector3d surface(0, r, 0);
					surface = q_x * surface;
					surface = q_z * surface;
					surface += R;
					wvis->point(surface, cv::Scalar(200, 50, 0));
				}
			}

			for (unsigned i = 1; i <= lat_divisions; i++) {
				double theta = (-3.14159 / lat_divisions) * i;
				Eigen::Quaterniond q_x; q_x.w() = cos(theta / 2); q_x.vec() = X_v * sin(theta / 2);

				for (unsigned j = 0; j < long_divisions; j++) {
					double theta_long = (3.15159 / long_divisions) * j;
					Eigen::Quaterniond q_z; q_z.w() = cos(theta_long / 2); q_z.vec() = Z_v * sin(theta_long / 2);


					Eigen::Vector3d surface(0, r, 0);
					surface = q_x * surface;
					surface = q_z * surface;
					surface += R;
					wvis->point(surface, cv::Scalar(255, 80, 0));
				}
			}

			// Draw LTP
			// --------------------------------------------------------------------------------------

			static constexpr double LTP_SIZE = 500000;               // m
			static constexpr double LTP_square_size = 100000;


			const int LTP_steps = (LTP_SIZE * 2) / LTP_square_size;

			Eigen::Vector3d LTP_xstart(-LTP_SIZE, 0, LTP_SIZE);
			Eigen::Vector3d LTP_xend(-LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->vector(LTP_xstart, LTP_xend, cv::Scalar(100, 100, 100, 0));

				LTP_xstart.z() = LTP_xstart.z() + LTP_square_size;
				LTP_xend.z() = LTP_xend.z() + LTP_square_size;
			}

			LTP_xstart = Eigen::Vector3d(-LTP_SIZE, 0, LTP_SIZE);
			LTP_xend = Eigen::Vector3d(-LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->vector(LTP_xstart, LTP_xend, cv::Scalar(100, 100, 100, 0));

				LTP_xstart.x() = LTP_xstart.x() + LTP_square_size;
				LTP_xend.x() = LTP_xend.x() + LTP_square_size;
			}
		}

		void draw_LTP()
		{
			static constexpr double LTP_SIZE = 300;              // m, linear magnitude of a single edge of the square boundary of the Local Tangent Plane (i.e., LTP)
			static constexpr double LTP_square_size = 50;        // m, edge size for the subordinate square used to demonstrate distance within the LTP

			const int LTP_steps = (LTP_SIZE * 2) / LTP_square_size;

			Eigen::Vector3d LTP_xstart(-LTP_SIZE, 0, -LTP_SIZE);
			Eigen::Vector3d LTP_xend(LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->project(LTP_xstart, LTP_xend, wvis_psi, wvis_theta, wvis_r, cv::Scalar(100, 100, 100, 0));

				LTP_xstart.z() = LTP_xstart.z() + LTP_square_size;
				LTP_xend.z() = LTP_xend.z() + LTP_square_size;
			}

			LTP_xstart = Eigen::Vector3d(-LTP_SIZE, 0, LTP_SIZE);
			LTP_xend = Eigen::Vector3d(-LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->project(LTP_xstart, LTP_xend, wvis_psi, wvis_theta, wvis_r, cv::Scalar(100, 100, 100, 0));

				LTP_xstart.x() = LTP_xstart.x() + LTP_square_size;
				LTP_xend.x() = LTP_xend.x() + LTP_square_size;
			}
		}

		void draw_vector(Eigen::Vector3d position, Eigen::Vector3d v, cv::Scalar color, bool scale=true)
		{
			static const Eigen::Vector2i surface_origin_offset(500, 400);
			cv::Point origin(surface_origin_offset.x() + position.x() * meter_scale,
				(tmatx - 1) - surface_origin_offset.y() - position.y() * meter_scale
			);
			
			Eigen::Vector3d v_ = position + v * 30;
			if(!scale) {  v_ = position + v;}
			
			cv::Point y_end(surface_origin_offset.x() + (v_.x()) * meter_scale,
				(tmatx - 1) - surface_origin_offset.y() - (v_.y() * meter_scale)
			);
			cv::line(test_mat, origin, y_end, color, 1);
		}

		Eigen::Vector3d calculate_surface_normal(int index)
		{
			double spacing = ((2 * M_PI) / N_FIN);
			double theta = 2 * M_PI - spacing * (double)index;

			double y = cos(theta) * (BT_radius + FIN_H * 1);
			double z = sin(theta) * (BT_radius + FIN_H * 1);
			Eigen::Vector3d ret(0, y, z);
			return ret;
		}

		Eigen::Vector3d calculate_fin_normal(int index)
		{
			Eigen::Vector3d x_r((BT_length / -2) + FIN_L / 2, 0, 0);
			Eigen::Vector3d yz_r = calculate_surface_normal(index);
			Eigen::Vector3d X_AXIS(1, 0, 0);

			
			Eigen::Vector3d ret = (X_AXIS).cross(yz_r);
			ret.normalize();
			DBGLN("Magnitude of ret is %f (%f %f %f)", ret.norm(), ret.x(), ret.y(), ret.z());
			return ret;
		}

		Eigen::Vector3d calculate_fin_offset(int index)
		{
			Eigen::Vector3d x_r((BT_length / -2) + FIN_L / 2, 0, 0);

			//DBGLN("vertical distance to fin %i is %f", index, x_r.x());

			Eigen::Vector3d yz_r = calculate_surface_normal(index);
			yz_r *= 0.75;
			//DBGLN("Magnitude of surface normal is %f", yz_r.norm());

			Eigen::Vector3d ret = x_r + yz_r;
			//DBGLN("Magnitude of ret is %f", ret.norm());
			return ret;
		}

		Eigen::Vector3d calculate_force_on_fin(int fin_index, Eigen::Vector3d v)
		{

			
			double v2 = v.norm() * v.norm();
			//if (v2 < 0) {
			//	v2 = -v2;
			//}
			
			Eigen::Vector3d n = calculate_fin_normal(fin_index);
			DBGLN("Magnitude of fin normal is %f", n.norm());
			const double S = n.dot(v);

			const double L = 0.00462777777777 * rho * v2 * S * C_L;

			Eigen::Vector3d ret = L * n;
			DBGLN("force for fin %i is %f", fin_index, ret);
			
			return ret;
		}

		Eigen::Vector3d f(double t, Eigen::Vector3d v, Eigen::Vector3d p)
		{
		    // -------------------------------------------------------------------
			// --- Gravitational acceleration
			// -------------------------------------------------------------------
			static const long double G   = 6.67408 * pow(10, -11);
			static const long double M_e = 5.97220 * pow(10, 24);
			static const long double r   = 6.37100 * pow(10, 6);

			const Eigen::Vector3d R(0, -r, 0);
		    Eigen::Vector3d V = R - p;

			double g = G * (           M_e  
				           / // ---------------------
				                 pow(V.norm(), 2)
					       );
			
			Eigen::Vector3d gravity_direction = R - p;
			V.normalize();
			Eigen::Vector3d gravitational_acceleration = g * V;

			//DBGLN("g is %f", g);
			//DBGLN("p is %f, %f, %f", p.x(), p.y(), p.z());
	
		    ///////////////////////////////////////////////////////////////////////

			//// --- Draw gravity direction --- start ------------------------------------------
			//Eigen::Vector2i surface_origin_offset(500, 400);
			//cv::Point origin(surface_origin_offset.x() + p.x() * meter_scale,
			//	(tmatx - 1) - surface_origin_offset.y() - p.y() * meter_scale
			//);
			

			// y = (tmatx - 1) - surface_origin_offset.y - p.y() * meter_scale
			// y - (tmatx - 1) + surface_origin_offset.y = p.y() * -meter_scale
			// 
			// y + surface_origin_offset.y() = tmx-1 + (p.y() * -meter_scale)
			// (y + soe.y() - tmx-1) / -meter_scale = p.y()

			//cv::Point end(surface_origin_offset.x() + (gravity_direction + p).x() * meter_scale,
			//	(tmatx - 1) - surface_origin_offset.y() - (gravity_direction + p).y() * meter_scale
			//);
			//cv::line(test_mat, origin, end, cv::Scalar(255, 0, 0, 50), 1);

	
			//////////////////////////////////////////////////////////////////////

			// --- Aerodynamic Force 
			// -------------------------------------------------------------------
			
			double u = v.norm();

			u *= u;

			long double F_d = (0.5 * rho * u * C_d * A) / mass;

			Eigen::Vector3d x = v * -1;
			x.normalize();
			x *= F_d;

			Eigen::Vector3d aerodynamic_force = x / mass;
			//DBGLN("Aerodynamic force is %f", aerodynamic_force.norm());

			///////////////////////////////////////////////////////////////////////

			// --- Thrust
			// --------------------------------------------------------------------

			Eigen::Vector3d thrust_direction = v;
			thrust_direction.normalize();

			if (t < 2.5) {
				thrust_direction *= 35; // N
			}
			else 
				thrust_direction *= 0;

			//DBGLN("gravitational acceleration %f", gravitational_acceleration.norm());

			return gravitational_acceleration + aerodynamic_force + thrust_direction;
		}

		Eigen::Vector3d g(double time, Eigen::Vector3d v, Eigen::Vector3d p)
		{

			Eigen::Vector3d I( 0.5  * mass * BT_radius * BT_radius, 
				               0.25 * mass * BT_radius * BT_radius + 0.833 * mass * BT_length * BT_length, 
							   0.25 * mass * BT_radius * BT_radius + 0.833 * mass * BT_length * BT_length
							 );

			Eigen::Quaterniond q_o; q_o.w() = cos(-3.14159 / 4); q_o.vec() = (attitude * Eigen::Vector3d(1, 0, 0)) * sin(-3.14159 / 4);
			v = (attitude.conjugate() * v) * -1;
			//v = q_o * v;


			Visualizer->draw_vector(attitude * Eigen::Vector3d(1, 0, 0), cv::Scalar(255, 0, 0));
			Visualizer->draw_vector(attitude * Eigen::Vector3d(0, 1, 0), cv::Scalar(0, 255, 0));
			Visualizer->draw_vector(attitude * Eigen::Vector3d(0, 0, 1), cv::Scalar(0, 0, 255));


			for (int i = 0; i < N_FIN; i++) {
				Eigen::Vector3d r = calculate_fin_offset(i);
				//Visualizer->draw_vector(attitude*r, cv::Scalar(2, 50, 200));
				Visualizer->draw_vector(attitude * (v * -0.1), cv::Scalar(255, 0, 255));
				Visualizer->connect_vectors(attitude*r, attitude*(0.02 * calculate_fin_normal(i) + r), cv::Scalar(0, 255, 255));

				Eigen::Vector3d fin_component = calculate_force_on_fin(i, v);
				Visualizer->connect_vectors(attitude * r, attitude * ((fin_component) + r), cv::Scalar(255, 50, 0));
				DBGLN("(Fin %i) r is %f", i, r.norm());
			}

			// 


			// -------------------------------------------------------------------------
			// --- Calculate angular acceleration
			// -------------------------------------------------------------------------

			/* --- X axis ------------------------------------------------------------*/
			/* -----------------------------------------------------------------------*/

			Eigen::Vector3d omega_x_n1 = Eigen::Vector3d(0, 0, 0);
			for (int n = 0; n < N_FIN; n++) {
				Eigen::Vector3d r_x = calculate_fin_offset(n);
				r_x.x() = 0;
				
				// Anuglar velocity for this axis
				Eigen::Vector3d omega_x_n = Eigen::Vector3d(omega.x(), 0, 0);

				// Corrective term to account for projectile rotation in fin force calculations
				Eigen::Vector3d FV_x = r_x.cross(omega_x_n);

				Eigen::Vector3d F_x = calculate_force_on_fin(n, v - FV_x);
				F_x.x() = 0; // null x-axis

				Eigen::Vector3d alpha = (r_x.cross(F_x)) / I.x();
				omega_x_n1 += omega_x_n + alpha * h;

				//printf("omega_x_n1 components: \n x: %f\n, y: %f\n, z: %f\n", omega_x_n1.x(), 
				//	                                                       omega_x_n1.y(), 
				//	                                                       omega_x_n1.z());

				//omega_x_n1 *= 0.01;
				//Visualizer->draw_vector(attitude * (omega_x_n1), cv::Scalar(0, 255, 255));

				//omega.x() += alpha.y() * h;	
			}

			/* --- Y axis ------------------------------------------------------------*/
			/* -----------------------------------------------------------------------*/

			Eigen::Vector3d omega_y_n1 = Eigen::Vector3d(0, 0, 0);
			for (int n = 0; n < N_FIN; n++) {
				Eigen::Vector3d r_y = calculate_fin_offset(n);
				r_y.y() = 0;

				// Anuglar velocity for this axis
				Eigen::Vector3d omega_y_n = Eigen::Vector3d(0, omega.y(), 0);

				// Corrective term to account for projectile rotation in fin force calculations
				Eigen::Vector3d FV_y = r_y.cross(omega_y_n);

				Eigen::Vector3d F_y = calculate_force_on_fin(n, v - FV_y);
				F_y.y() = 0; // null y-axis

				Eigen::Vector3d alpha = (r_y.cross(F_y)) / I.y();
				omega_y_n1 += omega_y_n + alpha * h;
				Visualizer->draw_vector(attitude * (omega_y_n1), cv::Scalar(90, 255, 20));
				

				//omega.y() += alpha.y() * h;
			}

			/* --- Z axis ------------------------------------------------------------*/
		    /* -----------------------------------------------------------------------*/

			Eigen::Vector3d omega_z_n1 = Eigen::Vector3d(0, 0, 0);
			for (int n = 0; n < N_FIN; n++) {
				Eigen::Vector3d r_z = calculate_fin_offset(n);
				r_z.z() = 0;

				// Anuglar velocity for this axis
				Eigen::Vector3d omega_z_n = Eigen::Vector3d(0, 0, omega.z());

				// Corrective term to account for projectile rotation in fin force calculations
				Eigen::Vector3d FV_z = r_z.cross(omega_z_n);

				Eigen::Vector3d F_z = calculate_force_on_fin(n, v);
				 F_z.z() = 0; // null z-axis

				Eigen::Vector3d alpha = (r_z.cross(F_z)) / I.z();
				omega_z_n1 += omega_z_n + alpha * h;
				Visualizer->draw_vector(attitude * (omega_z_n1), cv::Scalar(90, 20, 255));

				//omega.z() += alpha.z() * h;
			}

			Eigen::Vector3d omega_t = omega_x_n1 + omega_y_n1 + omega_z_n1;
			//printf("norm of omega_t is %f\n", omega_t.norm());
			return omega_t;
		}

		void iterate()
		{
			Eigen::Vector3d k_1 = f(time          , velocity                  ,  p                                             );
			Eigen::Vector3d k_2 = f(time + h / 2  , velocity + (h / 2) * k_1  ,  p + velocity * (h / 2) + (0.5) * k_1 * h * h  );
			Eigen::Vector3d k_3 = f(time + h / 2  , velocity + (h / 2) * k_2  ,  p + velocity * (h / 2) + (0.5) * k_2 * h * h  );
			Eigen::Vector3d k_4 = f(time + h      , velocity +  h      * k_3  ,  p + velocity *  h      + (0.5) * k_3 * h * h  );

			// RK slope average ////////////////////////////////////////////
			Eigen::Vector3d k = ((double)1 / (double)6) * (k_1 + 2*k_2 + 2*k_3 + k_4);

			// Here, the position is integrated based on the velocity yielded
			// by the slope estimate. The ordering of this step prior to the 
			// velocity update may seem confounding, but this is not a mistake. 
			// Instead, this manner of ordering allows the prior velocity to 
			// be considered during integration of the position, and in turn,
			// this allows a moderately more accurate estimation of the velocity 
			// from the trapezoidal rule. 
			p += ( h * velocity + ((double)0.5)*k*h*h );

			// Velocity update
			velocity = velocity + h * k;

			//velocity = velocity + k_1 * h;
			//p += velocity * h;
			
			// Basis of main reference frame
			Eigen::Vector3d X_O(1, 0, 0);
			Eigen::Vector3d Y_O(0, 1, 0);
			Eigen::Vector3d Z_O(0, 0, 1);

			// Time update
			time += h;

			// -------------------------------------------------------------------------
			// --- Begin angular acceleration portion ----------------------------------
			// -------------------------------------------------------------------------

			Eigen::Vector3d omega_t = g(time, velocity, p);
			//printf("omega_t: %f\n", omega_t.norm());

			// Translate to LTP frame
			omega_t = attitude * omega_t;

			double rv_norm = (omega_t).norm() * h;
			//printf("rotating by %f\n", rv_norm);
			omega_t.normalize();

			Eigen::Quaterniond Omega; Omega.w() = cos(rv_norm / 2); Omega.vec() = omega_t * sin(rv_norm / 2);

			//attitude = Omega * attitude;

			// Basis vectors are rotated in the LTP frame; they are invariant in that of the vehicle
			X_v = attitude * X_O;
			Y_v = attitude * Y_O;
			Z_v = attitude * Z_O;
			
			//Visualizer-> vector(Eigen::Vector3d(0, 0, 0), X_v, cv::Scalar(0, 0, 255, 255));
			//Visualizer-> vector(Eigen::Vector3d(0, 0, 0), Y_v, cv::Scalar(0, 255, 0, 255));
			//Visualizer-> vector(Eigen::Vector3d(0, 0, 0), Z_v, cv::Scalar(255, 0, 0, 255));

			/*draw_vector(p, X_v, cv::Scalar(0, 0, 255, 255));
			draw_vector(p, Y_v, cv::Scalar(0, 255, 0, 255));
			draw_vector(p, Z_v, cv::Scalar(255, 0, 0, 255));*/
		
			//xdraw_vector(p, velocity, cv::Scalar(255, 0, 255));

			////////////////////////////////////////////////////////////////////////////
			// ---------------------------------------------------------------------- //
			////////////////////////////////////////////////////////////////////////////
			////////////////////////////////////////////////////////////////////////////
			// ---------------------------------------------------------------------- //
			////////////////////////////////////////////////////////////////////////////
			/**************************************************************************/
			//Visualizer->recalculate_camera_position();
			wvis->recalculate_camera_position();

			//Visualizer->draw_point(X_v * (BT_length / 2), cv::Scalar(255, 10, 255));
			//Visualizer->draw_point(Eigen::Vector3d(0, 0, 0), cv::Scalar(0, 255, 255));

			for (int i = 0; i < 36; i++)
			{
				double theta = 2 * M_PI - ((2 * M_PI) / 36.0) * i;
				Eigen::Vector3d d = X_v * (BT_length/2);
				d += Y_v * (cos(theta) * BT_radius);
				d += Z_v * (sin(theta) * BT_radius);

				Visualizer->draw_point(d, cv::Scalar(255, 0, 255));
				Eigen::Vector3d tube_segment = X_v * -BT_length;
				Visualizer->connect_vectors(d, d+tube_segment, cv::Scalar(100, 100, 100, 100));
			}

			// draw fins
			for (int i = 0; i < 4; i++) 
			{
				double theta = 2 * M_PI - ((2 * M_PI) / 4) * i;
				Eigen::Vector3d d = X_v * (-BT_length / 2);
				d += Y_v * (cos(theta) * BT_radius);
				d += Z_v * (sin(theta) * BT_radius);

				Eigen::Vector3d t = d;
				t += Y_v * (cos(theta) * FIN_H);
				t += Z_v * (sin(theta) * FIN_H);
				Visualizer->connect_vectors(t, d, cv::Scalar(100, 100, 100, 255));

				Eigen::Vector3d t_f = t + X_v * FIN_L;
				Visualizer->connect_vectors(t, t_f, cv::Scalar(100, 100, 100, 255));
				Visualizer->connect_vectors(d + X_v * FIN_L, t_f, cv::Scalar(100, 100, 100, 255));
			}

			// draw nose
			for (int i = 0; i < 36; i++)
			{
				// surface normal for offsetting nose segment
				double theta = 2 * M_PI - ((2 * M_PI) / 36) * i;
				Eigen::Vector3d d = X_v * (BT_length / 2);
				d += Y_v * (cos(theta) * BT_radius);
				d += Z_v * (sin(theta) * BT_radius); 

				Eigen::Vector3d f = X_v * (3 * 0.02777 + BT_length/2) ;
				Visualizer->connect_vectors(d, f, cv::Scalar(100, 100, 100, 255));
			}



			Eigen::Vector3d g1 = Eigen::Vector3d(0, 100, 100);
			Eigen::Vector3d g2 = Eigen::Vector3d(0, -100, -100);

			//wvis->draw_from_source(p, cv::Scalar(255, 0, 0, 255));
			//wvis->draw_from_source(velocity, cv::Scalar(255, 0, 0, 255));

		/*	static constexpr double LTP_SIZE = 50000000;
			static constexpr double LTP_square_size = 1000;
			const int LTP_steps = (LTP_SIZE * 2) / LTP_square_size;

			Eigen::Vector3d LTP_xstart(LTP_SIZE, 0, -LTP_SIZE);
			Eigen::Vector3d LTP_xend(-LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->vector(LTP_xstart, LTP_xend, cv::Scalar(30, 30, 30, 0));

				LTP_xstart.z() = LTP_xstart.z() + LTP_square_size;
				LTP_xend.z() = LTP_xend.z() + LTP_square_size;
			}

			LTP_xstart = Eigen::Vector3d(-LTP_SIZE, 0, LTP_SIZE);
			LTP_xend = Eigen::Vector3d(-LTP_SIZE, 0, -LTP_SIZE);

			for (int i = 0; i < LTP_steps; i++)
			{
				wvis->vector(LTP_xstart, LTP_xend, cv::Scalar(30, 30, 30, 0));

				LTP_xstart.x() = LTP_xstart.x() + LTP_square_size;
				LTP_xend.x() = LTP_xend.x() + LTP_square_size;
			}*/

			

			wvis->project(p, p + velocity, wvis_psi, wvis_theta, wvis_r, cv::Scalar(255, 0, 0, 255));
			wvis->project_point(p, wvis_psi, wvis_theta, wvis_r, cv::Scalar(0, 0, 255, 255));
			
			attitude = Omega * attitude;
			Visualizer->draw();
			wvis->draw();
		}

		void draw_rigid_body(int n = 0)
		{
			Visualizer->draw();
		//	test_mat = cv::Scalar(0, 0, 0, 255);

			Eigen::Vector2i surface_origin_offset(500, 400);
			

			Eigen::Vector3d center(0, -6371000.0, 0);
			cv::Point center_point(surface_origin_offset.x() + center.x() * meter_scale, 
				                   (tmatx - 1) - surface_origin_offset.y() - center.y() * meter_scale
			                      );

			cv::circle(test_mat, center_point, (int)6371000 * meter_scale, cv::Scalar(255, 255, 0, 255), 1);
			

			cv::drawMarker(test_mat, center_point, cv::Scalar(10, 255, 255, 255), 0, 15, 2);
			cv::Point origin( surface_origin_offset.x() + p.x()*meter_scale ,
					           (tmatx - 1) - surface_origin_offset.y() - p.y()*meter_scale 
			                );
				
			cv::drawMarker(test_mat, origin, cv::Scalar(10, 10, 255, 255), 0, 1, 2);

			cv::Point velocity_end(        origin.x + velocity.x()*meter_scale,
							   	   (uint16_t)((double)origin.y - velocity.y()*meter_scale)
			                      );
			//cv::line(test_mat, origin, velocity_end, cv::Scalar(255, 0, 10, 255), 1);

			cv::Point attitude_end(origin.x + attitude.x(),
								   (uint16_t)((double)origin.y - attitude.y())
			                      );
			//cv::line(test_mat, origin, velocity_end, cv::Scalar(0, 255, 0, 255), 3);
			
			//cv::namedWindow("flight profile", cv::WINDOW_AUTOSIZE);
			//cv::imshow("flight profile", test_mat);
			
			Visualizer->clear();
		}

		void iterate_multi()
		{
			draw_scales();

			draw_LTP();
			Visualizer->draw();

			while (1) {
				while (!(p.y() < 0)) {

					DBGLN("\n");
					DBGLN("Velocity: %f m/s", velocity.norm());
					DBGLN("Altitude: %f meters", p.y());
					DBGLN("Time: %f seconds", time);

					printf("Velocity: %f meters per second\n", velocity.norm());
					printf("Altitude: %f meters\n", p.y());


					draw_rigid_body();
					iterate();
					cv::waitKey(10);
				//	cv::waitKey(0);
					Visualizer->clear();
				}

				velocity << 0.1, 20, 0.1;
				p = Eigen::Vector3d(0, 1, 0);
				time = 0;
				attitude.w() = 0; attitude.vec() = Eigen::Vector3d(0, 0, 0);

				omega << 0, 0, 0;


				Visualizer->clear();
				wvis->clear();


				double theta_p = 0.0;
				double theta_y = 1.5;
				double theta_r = 0.9;

				// Offset from the reference frame by pi/2 about the Z axis
				Eigen::Quaterniond q_o; q_o.w() = cos(3.14159 / 4); q_o.vec() = X_v * sin(3.14159 / 4);

				Eigen::Quaterniond q_y; q_y.w() = cos(theta_p / 2); q_y.vec() = Y_v * sin(theta_p / 2);
				Eigen::Quaterniond q_z; q_z.w() = cos(theta_y / 2); q_z.vec() = Z_v * sin(theta_y / 2);
				Eigen::Quaterniond q_x; q_x.w() = cos(theta_r / 2); q_x.vec() = X_v * sin(theta_r / 2);

				attitude = q_x * q_z * q_y;


				draw_LTP();
			}
		}

		avtrax::flight_report simulate_for_parameters(Eigen::Vector3d p_initial, double v_initial, double theta_launchrail)
		{

			Eigen::Vector3d l_velocity = Eigen::Vector3d(0, v_initial, 0);

			const Eigen::Vector3d Z_V_GLOBAL(0, 0, 1); 
		

			Eigen::Quaterniond q_l; q_l.w() = cos(theta_launchrail / 2); q_l.vec() = Z_V_GLOBAL * sin(theta_launchrail / 2);
			l_velocity = q_l * l_velocity;
			velocity = l_velocity;

			std::cout << velocity << std::endl;

			p = p_initial;

			//omega << 0, 0, 0;

			H_ = 0;

			test_mat = cv::Mat_<cv::Vec<uint8_t, 4>>(tmatx, tmaty);
			test_mat = cv::Scalar(0, 0, 0, 255);

			//Visualizer = new avtrax::visualizer(30, 0.9, 0.9, "Visualization", 600);
			//wvis = new avtrax::visualizer(30, 0.9, 0.9, "World", 0.00005);

			double theta_p = 0.0;
			double theta_y = 1.5;
			double theta_r = 0.0;

			// Offset from the reference frame by pi/2 about the X axis
			Eigen::Quaterniond q_o; q_o.w() = cos(3.14159 / 4); q_o.vec() = X_v * sin(3.14159 / 4);

			Eigen::Quaterniond q_y; q_y.w() = cos(theta_p / 2); q_y.vec() = Y_v * sin(theta_p / 2);
			Eigen::Quaterniond q_z; q_z.w() = cos(theta_y / 2); q_z.vec() = Z_v * sin(theta_y / 2);
			Eigen::Quaterniond q_x; q_x.w() = cos(theta_r / 2); q_x.vec() = X_v * sin(theta_r / 2);

			attitude = q_x * q_z * q_y * q_o;

			
			avtrax::flight_report ret;

			ret.mass = mass;
			ret.position_at_apogee = p;
			ret.elevation = theta_launchrail;
			ret.launch_direction = velocity; ret.launch_direction.normalize();
			ret.initial_velocity = v_initial; 

			draw_scales();

			time = 0;
			while (1)
			{
				Visualizer->clear();
				
				iterate();

				Visualizer->draw();
				draw_LTP();

				if (p.y() > ret.position_at_apogee.y())
				{
					ret.position_at_apogee = p;
					ret.time_to_apogee = time;
				}

				if (p.y() < 0) break;
			}



			return ret;
		}
	};
};

#endif INTEGRATOR_HPP