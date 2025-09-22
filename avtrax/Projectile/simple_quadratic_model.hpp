#ifndef AVTRAX_SIMPLE_QUADRATIC_MODEL__
#define AVTRAX_SIMPLE_QUADRATIC_MODEL__

#include <iostream>
#include <stdio.h>
#include <cmath>
#include <thread>

#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

#include <Eigen/Dense>

#include "avtrax_chart.hpp"
#include "visualizer.hpp"
#include "flight_report.h"
#include "AVTRAX_utilities.hpp"

namespace avtrax {

	class simple_quadratic_model {
	private:
		double quadratic{ 0.0 };
		double constant { 0.0 };
		double linear   { 0.0 };

		std::vector<std::pair<double, double>> data;
		avtrax::avtrax_chart* chart;
		avtrax::visualizer* fvis;

		Eigen::Vector2d gradient_max;

	public:
		simple_quadratic_model(std::vector<std::pair<double, double>> n_data) :
			data(n_data)
		{
			chart = new avtrax::avtrax_chart("Quadratic Regression Model", cv::Scalar(0, 0, 0, 255));
			fvis = new avtrax::visualizer(30, 0.9, 0.9, "Fitness Landscape", 0.5);
			gradient_max = Eigen::Vector2d(0, 0);
		}

		double S(double beta_0, double beta_1)
		{
			// First pair element encodes a, second b -- i.e.,
			// beta_0 = quadratic coefficient, beta_1 = constant coefficient

			double sum = 0;
			for (auto i : data) {
				double x_i = i.first;
				double y_i = i.second;

				const double model = (x_i * x_i * beta_0) + beta_1;
				sum += pow((model - y_i), 2);
			}

			static constexpr double S_coefficient = 0.000000000001;
			return sum * S_coefficient;
		}

		Eigen::Vector2d compute_gradient(Eigen::Vector3d p)
		{
			static constexpr double h = 0.01;
			const double x = p.x();
			const double y = p.y();

			// --- Quadratic term
			// -------------------------------------------------------------------------

			double delta_quadratic =          (S(x + h, y) - S(x, y))
				                     / //  ------------------------------
				                                      h
								     ;

			//
			// 
			// 
			
			// --- Constant term
			// -------------------------------------------------------------------------

			double delta_constant =            (S(x, y + h) - S(x, y))
				                    / //  --------------------------------
				                                        h
				                    ;

			return Eigen::Vector2d(delta_quadratic, delta_constant);
		}

		void draw_chart()
		{

			chart->clear();
			for (auto i : data) {
				chart->plot_point(i.first, i.second, cv::Scalar(255, 255, 255));

				printf("x: %f | y: %f\n", i.first, i.second);
				cv::waitKey(0);
			}
		}

		Eigen::Vector2d normalize_step(Eigen::Vector2d source, Eigen::Vector2d maximum_gradient)
		{
			//printf("Maximum gradient components: %f | %f \n", maximum_gradient.x(), maximum_gradient.y());

			static constexpr double x_domain = 600.00;
			static constexpr double y_domain = 16.00;

			// Maximum step size -- i.e., minimum number of steps required to traverse a domain
			static constexpr double min_traversal_steps = 50.00;

			// Particular step sizes are derivable from the above specification
			const double x_step_max = x_domain / min_traversal_steps;
			const double y_step_max = y_domain / min_traversal_steps;

			const double x_coefficient = abs(x_step_max / maximum_gradient.x());
			const double y_coefficient = abs(y_step_max / maximum_gradient.y());

			source.x() *= x_coefficient;
			source.y() *= y_coefficient;

			return source;
		}

		Eigen::Vector3d compute_normalized_gradient(Eigen::Vector3d p)
		{
			// 1.
			// 
			// Gradient at position
			// --------------------------------------------------------------------------
			Eigen::Vector2d gradient = compute_gradient(p); 



			// 2.
			// 
			// Normalization / automatic adjustment and modulation functions
			// --------------------------------------------------------------------------
			gradient = normalize_step(gradient, gradient_max);
			gradient = normalize_step_size(gradient);



			// 3.
			// 
			// Scaling of yielded value -- the unmodulated form may be adequately 
			// insubstantial to produce an asymptotically-equitable erosion of 
			// efficacy for intutive contemplation and inspection methods
			// --------------------------------------------------------------------------
			static constexpr double scalar_for_overall_yield = 40;
			gradient *= scalar_for_overall_yield;


			// 4.
			//
			// Specific scaling of the product's components
			// --------------------------------------------------------------------------
			Eigen::Vector3d gradient_translated(gradient.x() * 0.5, gradient.y() * 8, 0);


			//
			return gradient_translated;
		}

		void draw_gradient_field()
		{
			fvis->recalculate_camera_position();

			Eigen::Vector3d p_1(-310, -400, 0);
			Eigen::Vector2d g_1 = compute_gradient(p_1);
			fvis->vector(Eigen::Vector3d(p_1.x(), p_1.y(), 0),
				         Eigen::Vector3d(p_1.x(), p_1.y(), S(p_1.x(), p_1.x())),
				         cv::Scalar(255, 255, 255)
			);
			if (p_1.x() > gradient_max.x()
				|| p_1.y() > gradient_max.y()
				) gradient_max = g_1;


			Eigen::Vector3d p_2(-310, 500, 0);
			Eigen::Vector2d g_2 = compute_gradient(p_2);
			fvis->vector(Eigen::Vector3d(p_2.x(), p_2.y(), 0),
						 Eigen::Vector3d(p_2.x(), p_2.y(), S(p_2.x(), p_2.x())),
						 cv::Scalar(255, 255, 255)
			);
			if (p_2.x() > gradient_max.x()
				|| p_2.y() > gradient_max.y()
				) gradient_max = g_2;

			Eigen::Vector3d p_3(300, -400, 0);
			Eigen::Vector2d g_3 = compute_gradient(p_3);
			fvis->vector(Eigen::Vector3d(p_3.x(), p_3.y(), 0),
						 Eigen::Vector3d(p_3.x(), p_3.y(), S(p_3.x(), p_3.x())),
					     cv::Scalar(255, 255, 255)
			);
			if (p_3.x() > gradient_max.x()
				|| p_3.y() > gradient_max.y()
				) gradient_max = g_3;

			Eigen::Vector3d p_4(300, 500, 0);
			Eigen::Vector2d g_4 = compute_gradient(p_4);
			fvis->vector(Eigen::Vector3d(p_4.x(), p_4.y(), 0),
				         Eigen::Vector3d(p_4.x(), p_4.y(), S(p_4.x(), p_4.x())),
						 cv::Scalar(255, 255, 255)
			);
			if (p_4.x() > gradient_max.x()
				|| p_4.y() > gradient_max.y()
				)   gradient_max = g_4;



			///



			//   ( /// *** )
			//
			// The portion for constructing the gradient field is established below
			//
			// -----------------------------------------------------------------------------------------
			////////////////////////////////////////////////////////////////////////////////////////////
			


			printf("Maximum gradient components: %f | %f \n", gradient_max.x(), gradient_max.y());

			for (double ix = -310; ix < 300; ix += 25) {
				for (double iy = 0; iy < 400; iy += 25) {

					Eigen::Vector3d p(ix, iy, 0); //Evaluation position

					//Eigen::Vector2d gradient = compute_gradient(p); // Gradient at position
					//gradient = normalize_step(gradient, gradient_max);
					//gradient = normalize_step_size(gradient);
					//gradient *= 40;
					
					Eigen::Vector3d gradient_translated = compute_normalized_gradient(p);
					
					gradient_translated += p;

					fvis->vector(p, gradient_translated, cv::Scalar(255, 0, 0));
				}
			}
		}

		void draw_fitness_landscape()
		{
			fvis->clear();
			fvis->recalculate_camera_position();

			double min_s = 2000;
			double xmin = 0;
			double ymin = 0;

			avtrax::value_color_bar bar(&(fvis->bg_mat), cv::Rect(100, 100, 20, 100), 150, 0);
			bar.populate();

			draw_gradient_field();

			for (double ix = -0.5; ix <0.5; ix += 0.01) {
				for (double iy = -800; iy < 900; iy += 25) {
					Eigen::Vector3d p(ix, iy, S(ix, iy));
					fvis->point(p, cv::Scalar(0, 0, 255, 255));
					//p.z() = 0;
					//fvis->point(p, cv::Scalar(255, 255, 255, 255));

					const double grid_x = 10;
					const double grid_y = 20;

					Eigen::Vector3d v_grid_y(ix, (iy - grid_y), S(ix, iy - grid_y));
					fvis->vector(p, v_grid_y, bar.sample(S(ix, iy)));

					Eigen::Vector3d v_grid_x(ix - grid_x, iy, S(ix - grid_x, iy));
					fvis->vector(p, v_grid_x, bar.sample(S(ix, iy)));

					//printf("x: %f, y: %f, S: %f\n", ix, iy, S(ix, iy));

					if (S(ix, iy) < min_s) {
						min_s = S(ix, iy);
						xmin = ix;
						ymin = iy;
					}
				}
			}


			Eigen::Vector3d descender(-0.01, 200, 0);


			int i = 0;
			while (1) {

				printf("Descender: %f, %f\n", descender.x(), descender.y());
				chart->quadratic_intercept(100, descender.x(), descender.y());
				cv::waitKey(0);
				
				Eigen::Vector2d gradient = compute_gradient(descender);

				
				gradient = normalize_step(gradient, gradient_max);
				gradient = normalize_step_size(gradient);
				Eigen::Vector3d gradient_translated(gradient.x(), gradient.y(), 0);

				//Eigen::Vector3d gradient_translated(gradient.x() * 70, gradient.y() * 0.0015, 0);
				

				gradient_translated = compute_normalized_gradient(descender);
				static constexpr double step_coeffiecient = -1.9;
				gradient_translated *= step_coeffiecient;

				printf("Gradient:  dS / dx: %f    |    dS / dy: %f\n\n",
					gradient_translated.x(),
					gradient_translated.y()
				);
			
				fvis->vector(descender, descender + gradient_translated, cv::Scalar(0, 255, 255));
				fvis->draw();

				gradient_translated.y() *= 100;

				descender += gradient_translated;

				chart->quadratic_intercept(200, descender.x(), descender.y());

			
				

				cv::waitKey(0);
				
			}

			Eigen::Vector3d min_bottom(xmin, ymin, 0);
			Eigen::Vector3d min_top(xmin, ymin, 400);
			fvis->vector(min_bottom, min_top, cv::Scalar(0, 255, 0));
			printf("x and y at minimum are %f, %f\n", xmin, ymin);

			chart->slope_intercept(450, xmin, ymin);

			fvis->draw();
			cv::waitKey(0);
		}

	};
}

#endif AVTRAX_SIMPLE_QUADRATIC_MODEL__