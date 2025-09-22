#ifndef _CALC_HAMARTIA
#define _CALC_HAMARTIA

#include <iostream>
#include <opencv2/core.hpp>
#include <opencv2/highgui.hpp>

#include <Eigen/Core>

#include "Projectile/avtrax_chart.hpp"
#include "Projectile/AVTRAX_utilities.hpp"
#include "Projectile/integrator.hpp"
#include "Projectile/simple_quadratic_model.hpp"
#include "Projectile/simple_regression_model.hpp"
#include "Projectile/visualizer.hpp"


#include "Utilities/DBG.h"
#include "Utilities/digit_utilities.h"
#include "Utilities/mat_inspector.hpp"
#include "Utilities/problem_utilities.h"
#include "Utilities/random_source_wrapper.h"
#include "Utilities/round_to_interval.h"
#include "Utilities/sample_loader.hpp"

double calc_hamartia(avtrax::_LAMBDA_vector initial_LVs)
{
	avtrax::integrator test(initial_LVs);

	//test.iterate_multi();

	std::vector<avtrax::flight_report> reports;

	avtrax::flight_record_tracking flight_tracking;
	avtrax::flight_record_tracking external_model_tracking;



	static constexpr double sigma = 0.2;

	for (int sample = 0; sample < 50; sample++) {
		printf("Sample %i,\n", sample);

		double velocity_randomized = owj::normal_wrapper(14, sigma);
		double theta_randomized = owj::normal_wrapper((M_PI / 180.0) * 5, sigma);

		if (theta_randomized < 0) theta_randomized = 0;
		if (theta_randomized > ((M_PI / 180) * 10)) theta_randomized = ((M_PI / 180) * 15);

		avtrax::flight_report Report = test.simulate_for_parameters(Eigen::Vector3d(0, 1, 0), velocity_randomized, theta_randomized);
		cv::waitKey(100);

		flight_tracking.add_simulated_report(Report);

		printf("Initial velocity: %f\nElevation: %f\n", Report.initial_velocity, Report.elevation);


		reports.push_back(Report);
	}

	// load in flight reports
	std::vector<avtrax::flight_report> external_reports =
		avtrax::load_flight_reports_with_header("C:/avtrax/flights.txt");


	for (unsigned i = 0; i < external_reports.size(); i++) {
		std::cout << external_reports[i].altitude_at_apogee() << std::endl;

		external_model_tracking.add_simulated_report(external_reports[i]);
	}



	// Constraints for building variable ring
	std::vector<std::string> variable_identifiers;
	variable_identifiers.push_back("altitude_at_apogee");
	variable_identifiers.push_back("initial_velocity");
	variable_identifiers.push_back("elevation");


	// True to indicate exclusion; negative to indicate no objection to inclusion -- i.e., that the referenced flight_report is 
	// a satisfactory sample source
	std::function< bool(std::string lambda_variable_identifier, avtrax::flight_report lambda_flight_report) > exclusion_function =
		[=](std::string lambda_variable_identifier, avtrax::flight_report lambda_flight_report) -> bool
	{
		if (lambda_variable_identifier == "altitude_at_apogee" && lambda_flight_report.altitude_at_apogee() > 10000) {
			return true;
		}

		return false;
	};

	std::map < std::string, std::function< bool(std::string, avtrax::flight_report) > > simulation_exclusion_function =
		avtrax::flight_record_tracking::propagate_exclusion_map_function(exclusion_function,
			variable_identifiers
		);

	avtrax::IV_values* simulation_value_ring = flight_tracking.build_variable_value_ring(false,
		variable_identifiers,
		avtrax::flight_record_tracking::propagate_exclusion_map_function(exclusion_function,
			variable_identifiers)
	);

	avtrax::IV_values* external_sample_value_ring = external_model_tracking.build_variable_value_ring(false,
		variable_identifiers,
		avtrax::flight_record_tracking::propagate_exclusion_map_function(exclusion_function,
			variable_identifiers
		)
	);

	avtrax::simulation_metamodel test_metamodel(simulation_value_ring,
		powf(sigma, 2)
	);

	avtrax::simulation_metamodel external_metamodel(external_sample_value_ring,
		powf(sigma, 2)
	);

	// Explore value ring
	//test_metamodel.value_ring_diagnostics();

	//////////////////////////////////////////////////////////////////////////////
	// Variogram display chart for progressive values of h -- i.e., progressive lags
	//////////////////////////////////////////////////////////////////////////////


	avtrax::avtrax_chart variogram_chart("Empirical Semivariogram", cv::Scalar(0, 0, 0, 255), 500);
	variogram_chart.draw_scales();

	double Hmax = test_metamodel.H();
	printf("Maximum euclidean distance among samples: %f\n", Hmax);

	double apogee_mean = test_metamodel.dependent_mean();
	double external_mean = external_metamodel.dependent_mean();
	printf("Apogee mean: %f\n", apogee_mean);


	double apogee_variance = test_metamodel.apogee_sample_variance_from_ring();
	double ext_apogee_variance = external_metamodel.apogee_sample_variance_from_ring();
	printf("Apogee variance: %f\n", apogee_variance);

	//double variogram = test_metamodel.empirical_semivariogram(0.5, 0.2);

	bool fit_status = test_metamodel.fit_semivariogram_from_ring();
	bool fit_status_ext = external_metamodel.fit_semivariogram_from_ring();


	double last_empirical_semivariogram_value = test_metamodel.empirical_semivariogram(0.02, 0.1);
	double last_fitted_semivariogram_value = test_metamodel.fitted_model.nugget;
	double last_ext_semivariogram_value = test_metamodel.fitted_model.nugget;

	const double x_position_increment = 1;
	const double x_coefficient = 1;
	const double y_coefficient = 0.01;

	//double x = 0;

	for (double h = 0.02; h < Hmax; h += 0.005) {

		double i_empirical_semivariogram = test_metamodel.empirical_semivariogram(h, 0.1);

		double i_fitted_semivariogram = test_metamodel.fitted_model.gamma_of(h);

		double i_ext_semivariogram = external_metamodel.fitted_model.gamma_of(h);

		//if (!(abs(i_empirical_semivariogram) < 500)) {
		//	i_empirical_semivariogram = 0;
		//}

		printf("Empirical semivariogram: %f\n", i_empirical_semivariogram);
		printf("Fitted: %f\n", i_fitted_semivariogram);

		variogram_chart.plot_and_connect(h * x_coefficient,
			i_empirical_semivariogram * y_coefficient,
			(h - 0.005) * x_coefficient,
			last_empirical_semivariogram_value * y_coefficient,
			cv::Scalar(255, 255, 255, 255)
		);

		variogram_chart.plot_and_connect(h * x_coefficient,
			i_fitted_semivariogram * y_coefficient,
			(h - 0.005) * x_coefficient,
			last_fitted_semivariogram_value * y_coefficient,
			cv::Scalar(255, 0, 255, 255)
		);

		variogram_chart.plot_and_connect(h * x_coefficient,
			i_ext_semivariogram * y_coefficient,
			(h - 0.005) * x_coefficient,
			last_ext_semivariogram_value * y_coefficient,
			cv::Scalar(255, 0, 0, 255)
		);

		last_empirical_semivariogram_value = i_empirical_semivariogram;
		last_fitted_semivariogram_value = i_fitted_semivariogram;
		last_ext_semivariogram_value = i_ext_semivariogram;

		printf("Lag: %f | Cov: %f |",
			h,
			test_metamodel.fitted_model.cov_of(h)
		);

		cv::waitKey(0);
	}




	//////////////////////////////////////////////////////////////////////////////
	// Metamodel interpolation display 
	//////////////////////////////////////////////////////////////////////////////


	// Independent variable constraints for traversing the IV domain during the validative metamodel interpolation
	// instructed below

	// Initial velocity
	static constexpr double x_00_maximum = 16;
	static constexpr double x_00_minimum = 13.5;

	// Discharge elevation
	static constexpr double x_01_maximum = 0.3;
	static constexpr double x_01_minimum = 0.0;

	//const double interpolation_x_scale = 400 / x_00_maximum;
	//const double interpolation_y_scale = 900 / x_01_maximum;


	avtrax::avtrax_chart interpolation_chart("Interpolation Chart",
		cv::Scalar(0, 0, 0, 255),
		x_00_minimum - 0.0,
		x_00_maximum + 0.0,
		x_01_minimum - 0.1,
		x_01_maximum + 0.1,
		20,
		20,
		20,
		20
	);

	avtrax::avtrax_chart external_chart("Interpolation of external data",
		cv::Scalar(0, 0, 0, 255),
		x_00_minimum - 0.0,
		x_00_maximum + 0.0,
		x_01_minimum - 0.1,
		x_01_maximum + 0.1,
		20,
		20,
		20,
		20
	);




	// Color bar for representing the dependent variable values yielded by the metamodel during domain traversal
	cv::Mat_<cv::Vec<uint8_t, 4>> color_mat(120, 120);
	color_mat = cv::Scalar(0, 0, 0, 255);

	avtrax::value_color_bar interpolation_value(&color_mat,
		cv::Rect(0, 0, 90, 90),
		apogee_mean + sqrt(apogee_variance) * 2,
		apogee_mean - sqrt(apogee_variance) * 2
	);
	interpolation_value.populate();

	owj::mat_inspector("color mat", &color_mat);


	// Plot the samples; also print our apogee values
	for (unsigned i = 0; i < reports.size(); i++) {

		avtrax::flight_report R = reports[i];

		printf("Apogee: %f | Squared deviation from mean: %f\n",
			R.altitude_at_apogee(),
			(R.altitude_at_apogee() - apogee_mean) * (R.altitude_at_apogee() - apogee_mean)
		);

		double rx = R.initial_velocity;
		double ry = R.elevation;
		double a = R.altitude_at_apogee();

		cv::Scalar interpolation_value_color = interpolation_value.sample(a);

		interpolation_chart.plot_point_lozenge(rx, ry, interpolation_value_color);
		cv::waitKey(0);
	}


	for (unsigned i = 0; i < external_reports.size(); i++) {

		avtrax::flight_report R = external_reports[i];

		printf("Apogee: %f | Squared deviation from mean: %f\n",
			R.altitude_at_apogee(),
			(R.altitude_at_apogee() - apogee_mean) * (R.altitude_at_apogee() - apogee_mean)
		);

		double rx = R.initial_velocity;
		double ry = R.elevation;

		printf("rx %f  | ry %f ", rx, ry);

		double a = R.altitude_at_apogee();

		cv::Scalar interpolation_value_color = interpolation_value.sample(a);

		external_chart.plot_point_lozenge(rx, ry, interpolation_value_color);
		cv::waitKey(0);
	}



	//	Eigen::VectorXd x_0(2);
		//x_0(1) = 0.15;
	//	x_0(0) = 30.0;

		//std::cout << x_0 << "\n";


		//double z_interpolation = test_metamodel.Z_hat_x_0(x_0);

		//std::cout << "z_interpolation: " << z_interpolation << std::endl;

		///
		///
		/// 
	avtrax::visualizer* ivis = new avtrax::visualizer(0, 1, 1, "Metamodel interpolation", 15);
	static constexpr double x_00_scale = 100;
	static constexpr double x_01_scale = 300;
	static constexpr double zscale = 0.2;


	const unsigned x01_loop_iterations = (x_01_maximum - x_01_minimum) / 0.01;
	Eigen::Vector3d last_loop_array[x01_loop_iterations];

	for (unsigned i = 0; i < x01_loop_iterations; i++) {
		last_loop_array[i] = Eigen::Vector3d(0, 0, 0);
	}


	//test_metamodel.precompute_square_symmetrical_covariance_matrix();


	//////////////////////////////////////////
	//// Error calculation
	/////////////////////////////////////////

	double error_accumulator = 0;
	double N = 0;

	bool first_loop = true;
	for (double i_x_00 = x_00_minimum; i_x_00 < x_00_maximum; i_x_00 += 0.01) {

		Eigen::Vector3d l_z_rep = Eigen::Vector3d(0, 0, 0);

		bool first_inner_loop = true;
		for (double i_x_01 = x_01_minimum; i_x_01 < x_01_maximum; i_x_01 += 0.01) {

			// Coordinates of the immediate point to be interpolated during the traversal of the 
			// sample space

			Eigen::VectorXd momentary_sample_point(2);
			momentary_sample_point(0) = i_x_00;
			momentary_sample_point(1) = i_x_01;

			//double z_momentary_sample = test_metamodel.Z_hat_x_0(momentary_sample_point);
			avtrax::simulation_metamodel::KrigeResult Z_KR
				= test_metamodel.krige_ordinary_modeled(momentary_sample_point);

			double z_momentary_sample = Z_KR.mean;


			avtrax::simulation_metamodel::KrigeResult Z_R_EXT
				= external_metamodel.krige_ordinary_modeled(momentary_sample_point);

			double z_momentary_sr = Z_R_EXT.mean;

			double Z_error = (z_momentary_sample - z_momentary_sr);
			error_accumulator += Z_error;

			std::cout << "error" << Z_error << std::endl;


			//	if (!(abs(z_momentary_sample) < 1000)) {
			//		z_momentary_sample = 0;
			//	}


			printf("Interpolation: %f at", z_momentary_sample);
			std::cout << momentary_sample_point << "\n";

			cv::Scalar interpolation_value_color = interpolation_value.sample(z_momentary_sample);
			cv::Scalar ext_interpol_color = interpolation_value.sample(z_momentary_sr);

			interpolation_chart.plot_point(i_x_00, i_x_01, interpolation_value_color);
			external_chart.plot_point(i_x_00, i_x_01, ext_interpol_color);

			// Draw in 3D

			Eigen::Vector3d z_representation(((i_x_00 - 200) * x_00_scale),
				((z_momentary_sample - 400) * zscale),
				(i_x_01 * x_01_scale)
			);

			std::cout << "ivis point" << z_representation << std::endl;

			//ivis->draw_point(z_representation, interpolation_value_color);

			unsigned idx = (uint16_t)((i_x_01 - x_01_minimum) / 0.01);
			if (!first_loop) {
				ivis->connect_vectors(last_loop_array[idx],
					z_representation,
					interpolation_value_color
				);
			}
			last_loop_array[idx] = z_representation;


			if (!first_inner_loop) {
				ivis->connect_vectors(l_z_rep, z_representation, interpolation_value_color);
			}

			l_z_rep = z_representation;
			first_inner_loop = false;


		}

		first_loop = false;
		ivis->draw();
		printf("i_x_00: %f \n", i_x_00);
		cv::waitKey(1000);
	}
}





#endif // _CALC_HAMARTIA
