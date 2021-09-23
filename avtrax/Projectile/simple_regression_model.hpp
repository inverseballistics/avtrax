#ifndef AVTRAX_SIMPLE_REGRESSION_MODEL__
#define AVTRAX_SIMPLE_REGRESSION_MODEL__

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

	class simple_regression_model {
	private:
		double constant{ 0.0 };
		double linear{ 0.0 };

		std::vector<std::pair<double, double>> data;
		avtrax::avtrax_chart* chart;
		avtrax::visualizer* fvis;

		Eigen::Vector2d gradient_max;

	public:
		simple_regression_model(std::vector<std::pair<double, double>> n_data) :
			data(n_data)
		{
			chart = new avtrax::avtrax_chart("Regression Model", cv::Scalar(0, 0, 0, 255));
			fvis = new avtrax::visualizer(30, 0.9, 0.9, "Fitness Landscape", 0.75);
			gradient_max = Eigen::Vector2d(0, 0);
		}

		double S(double beta_0, double beta_1)
		{
			// First pair element encodes x, second y
			double sum = 0;
			for (auto i : data) {
				double x_i = i.first;
				double y_i = i.second;

				sum += pow((y_i - beta_0 - beta_1 * x_i), 2);
			}

			static constexpr double S_coefficient = 0.0001;
			return sum * S_coefficient;
		}

		Eigen::Vector2d compute_gradient(Eigen::Vector3d p)
		{
			static constexpr double h = 0.01;
			const double x = p.x();
			const double y = p.y();

			// --- Constant term
			// -------------------------------------------------------------------------

			double delta_constant = (S(x + h, y) - S(x, y))
				/ //  ------------------------------
				h
				;

			// --- Linear term
			// -------------------------------------------------------------------------

			double delta_linear = (S(x, y + h) - S(x, y))
				/ //  --------------------------------
				h
				;

			return Eigen::Vector2d(delta_constant, delta_linear);

		}

		void draw_chart()
		{
			chart->clear();
			for (auto i : data) {
				chart->plot_point(i.first, i.second, cv::Scalar(255, 255, 255));
			}
		}

		Eigen::Vector2d normalize_step(Eigen::Vector2d source, Eigen::Vector2d maximum_gradient)
		{
			//printf("Maximum gradient components: %f | %f \n", maximum_gradient.x(), maximum_gradient.y());
		
			static constexpr double x_domain = 600.00;
			static constexpr double y_domain = 8.00;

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

		void draw_gradient_field()
		{
			fvis->recalculate_camera_position();

			Eigen::Vector3d p_1(-100, -4, 0);
			Eigen::Vector2d g_1 = compute_gradient(p_1);
			fvis->vector(Eigen::Vector3d(p_1.x(), p_1.y() * 100, 0),
				Eigen::Vector3d(p_1.x(), p_1.y() * 100, S(p_1.x(), p_1.y())),
				cv::Scalar(255, 255, 255)
			);
			if (p_1.x() > gradient_max.x()
				|| p_1.y() > gradient_max.y()
				) gradient_max = g_1;


			Eigen::Vector3d p_2(-100, 4, 0);
			Eigen::Vector2d g_2 = compute_gradient(p_2);
			fvis->vector(Eigen::Vector3d(p_2.x(), p_2.y() * 100, 0),
				Eigen::Vector3d(p_2.x(), p_2.y() * 100, S(p_2.x(), p_2.y())),
				cv::Scalar(255, 255, 255)
			);
			if (p_2.x() > gradient_max.x()
				|| p_2.y() > gradient_max.y()
				) gradient_max = g_2;

			Eigen::Vector3d p_3(500, 4, 0);
			Eigen::Vector2d g_3 = compute_gradient(p_3);
			fvis->vector(Eigen::Vector3d(p_3.x(), p_3.y() * 100, 0),
				Eigen::Vector3d(p_3.x(), p_3.y() * 100, S(p_3.x(), p_3.y())),
				cv::Scalar(255, 255, 255)
			);
			if (p_3.x() > gradient_max.x()
				|| p_3.y() > gradient_max.y()
				) gradient_max = g_3;

			Eigen::Vector3d p_4(500, -4, 0);
			Eigen::Vector2d g_4 = compute_gradient(p_4);
			fvis->vector(Eigen::Vector3d(p_4.x(), p_4.y() * 100, 0),
				Eigen::Vector3d(p_4.x(), p_4.y() * 100, S(p_4.x(), p_4.y())),
				cv::Scalar(255, 255, 255)
			);
			if (p_4.x() > gradient_max.x()
				|| p_4.y() > gradient_max.y()
				)   gradient_max = g_4;

			printf("Maximum gradient components: %f | %f \n", gradient_max.x(), gradient_max.y());
			cv::waitKey(0);

			for (double ix = -100; ix < 500; ix += 25) {
				for (double iy = -4; iy < 4; iy += 0.25) {
					Eigen::Vector3d p(ix, iy, 0); //Evaluation position
					Eigen::Vector2d gradient = compute_gradient(p); // Gradient at position
					gradient = normalize_step(gradient, gradient_max);
					gradient = normalize_step_size(gradient);

					gradient *= 40;
					p.y() *= 100;

					Eigen::Vector3d gradient_translated(gradient.x(), gradient.y(), 0);
					//Eigen::Vector3d gradient_translated(gradient.x() * 70, gradient.y() * 0.15, 0);
					//gradient_translated.x() *= 70;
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

			for (double ix = -100; ix < 500; ix += 10) {
				for (double iy = -4; iy < 4; iy += 0.1) {
					Eigen::Vector3d p(ix, iy*100, S(ix, iy));
					fvis -> point(p, cv::Scalar(0, 0, 255, 255));
					//p.z() = 0;
					//fvis->point(p, cv::Scalar(255, 255, 255, 255));

					const double grid_x = 10;
					const double grid_y = 0.1;

					Eigen::Vector3d v_grid_y(ix, (iy - grid_y) * 100, S(ix, iy - grid_y));
					fvis->vector(p, v_grid_y, bar.sample(S(ix, iy)));

					Eigen::Vector3d v_grid_x(ix - grid_x, iy * 100, S(ix - grid_x, iy));
					fvis->vector(p, v_grid_x, bar.sample(S(ix, iy)));
					
					printf("x: %f, y: %f, S: %f\n", ix, iy*100, S(ix, iy));

					if (S(ix, iy) < min_s) {
						min_s = S(ix, iy);
						xmin = ix;
						ymin = iy;
					}
				}
			}

		
			Eigen::Vector3d descender(500, -4, 0);

			while (1) {
				Eigen::Vector2d gradient = compute_gradient(descender);

				printf("Gradient:  dS / dx: %f    |    dS / dy: %f\n", gradient.x(), gradient.y());
				gradient = normalize_step(gradient, gradient_max);
				gradient = normalize_step_size(gradient);
				Eigen::Vector3d gradient_translated(gradient.x(), gradient.y(), 0);

				//Eigen::Vector3d gradient_translated(gradient.x() * 70, gradient.y() * 0.0015, 0);
				static constexpr double step_coeffiecient = -10.0;
				gradient_translated *= step_coeffiecient;

				printf("Translated:  dS / dx: %f    |    dS / dy: %f\n\n", 
					   gradient_translated.x(), 
					   gradient_translated.y()
				       );
				//Eigen::Vector3d gradient_translated(gradient.x(), gradient.y(), 0);

				gradient_translated = descender + gradient_translated;

				fvis->vector(descender, gradient_translated, cv::Scalar(0, 255, 255));
				fvis->draw();
				chart->slope_intercept(450, gradient_translated.x(), gradient_translated.y());

				descender = gradient_translated;
				cv::waitKey(4);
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

#endif AVTRAX_SIMPLE_REGRESSION_MODEL__