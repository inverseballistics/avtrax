#ifndef AVTRAX_CHART_HPP
#define AVTRAX_CHART_HPP

#include <iostream>
#include <stdio.h>
#include <cmath>

#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

#include <Eigen/Dense>
#include "../Utilities/DBG.h"
#include "../Utilities/mat_inspector.hpp"

namespace avtrax {

	class value_color_bar {
	private:
		cv::Mat* base;
		cv::Mat bar;
		cv::Rect region;
		double upper;
		double lower;

	public:
		value_color_bar(cv::Mat* n_base, cv::Rect n_region, double n_upper, double n_lower) :
			base(n_base),
			upper(n_upper),
			lower(n_lower)
		{
			cv::Mat n_bar(*base, n_region);
			bar = n_bar;
		}

		void populate()
		{
			
			const double scale = (double)125 / ((double)bar.rows);

			for (int i = bar.rows - 1; i > 0; i--) {
				cv::Rect local_row(0, i, bar.cols - 1, 1);
				cv::Mat extracted_row(bar, local_row);

				//owj::mat_inspector("before any change", &extracted_row);
				cv::cvtColor(extracted_row, extracted_row, cv::COLOR_BGRA2BGR);
				cv::cvtColor(extracted_row, extracted_row, cv::COLOR_BGR2HSV);

				//owj::mat_inspector("before H change", &extracted_row);
				uint16_t H = scale * (double)i;
				extracted_row = cv::Scalar(H, 255, 255);
				

				cv::cvtColor(extracted_row, extracted_row, cv::COLOR_HSV2BGR);
				cv::cvtColor(extracted_row, extracted_row, cv::COLOR_BGR2BGRA);
				//owj::mat_inspector("after H change", &extracted_row);

				extracted_row.copyTo(cv::Mat(bar, local_row));

			}

			owj::mat_inspector("bar", &bar);
		}

		cv::Scalar sample(double value) {
			
			// Rows divided by range of expected values
			double scale_factor = (double)(bar.rows-1) / (upper - lower);

			// Scale factor times position of the value across the expected range thereof
			uint32_t row_to_sample = scale_factor * (value - lower);
				
			if (value < lower) { row_to_sample = 10; }
			if (value > upper) { row_to_sample = (bar.rows - 1); }
			
			// Adjust so lower values sample the lower end of the value spectrum
			row_to_sample = (bar.rows - 1) - row_to_sample;


			if (row_to_sample < 3) row_to_sample = 3;
 
			cv::Point p(10, row_to_sample);
			cv::Scalar ret = bar.at<cv::Vec<uchar, 4>>(p);
			return ret;
		}
	};

	class avtrax_chart {
	private:
		cv::Mat_<cv::Vec<uint8_t, 4>> test_mat;
		static constexpr unsigned int matx = 1200;
		static constexpr unsigned int maty = 1200;
		cv::Scalar mat_background;

		static constexpr double meter_scale = 2;
		static constexpr uint32_t scale_offset = 50;
		static constexpr uint32_t post_height = 10;
		static constexpr uint32_t font_height = 10;
		static constexpr uint32_t jump = 100;
		Eigen::Vector2i origin_offset;

		std::string chart_ident;
	public:
		avtrax_chart(std::string n_ident, cv::Scalar n_background)
		{
			chart_ident = n_ident;
			origin_offset = Eigen::Vector2i(scale_offset, maty / 2);
			test_mat = cv::Mat_<cv::Vec<uint8_t, 4>>(matx, maty);
			mat_background = n_background;
			test_mat = mat_background;

			draw_scales();
		}

		void clear()
		{
			test_mat = mat_background;
			draw_scales();
		}

		void set(std::vector<std::pair<double, double>> data)
		{
			for (auto i : data) {
				double x_i = i.first;
				double y_i = i.second;

				plot_point(x_i, y_i, cv::Scalar(owj::random_source_wrapper(255, 200),
												owj::random_source_wrapper(255, 200), 
												owj::random_source_wrapper(255, 200) 
											    )
						  );
			}
		}

		void draw_scales()
		{
			cv::Point start(scale_offset, matx - scale_offset);
			cv::Point end(maty - scale_offset, matx - scale_offset);
			cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
			end = start;
			end.y -= post_height;

			while (1) {
				double px = (start.x - origin_offset.x()) / meter_scale;
				double py = (double)(origin_offset.y() - scale_offset) / -meter_scale;

				cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
				cv::Point meter_end = start;
				meter_end.y = scale_offset;
				cv::line(test_mat, start, meter_end, cv::Scalar(20, 20, 20, 255));

				cv::Point font_origin = cv::Point(start.x, start.y + post_height + font_height);
				owj::draw_floating_point(&test_mat, px, font_origin, font_height);

				start.x += jump;
				end.x += jump;
				if (start.x > matx) break;
			}

			start = cv::Point(scale_offset, matx - scale_offset);
			end = cv::Point(scale_offset, 0);
			cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);

			end = start;
			end.x += post_height;

			cv::Rect vertical_scale_region(scale_offset - post_height - font_height, 0,
				post_height + font_height, matx - scale_offset);

			cv::Mat vertical_scale(test_mat, vertical_scale_region);
			cv::rotate(vertical_scale, vertical_scale, cv::ROTATE_90_COUNTERCLOCKWISE);

			while (1) {

				double px = (start.x - origin_offset.x()) / meter_scale;
				double py = ((double)((start.y - (int)matx) + (int)origin_offset.y())) / (-meter_scale);

				cv::line(test_mat, start, end, cv::Scalar(255, 255, 255, 255), 1);
				cv::Point font_origin(start.y, (vertical_scale.rows - (font_height / 2)));
				owj::draw_floating_point(&vertical_scale, py, font_origin, font_height);

				cv::Point meter_end = start;
				meter_end.x = matx - (scale_offset);
				cv::line(test_mat, start, meter_end, cv::Scalar(20, 20, 20, 255));

				DBGLN("Formula before division: %f", (double)((start.y - (int)tmatx) + (int)surface_origin_offset.y()));
				DBGLN("py: %f / start.y: %i", p, start.y);

				start.y -= jump;
				end.y -= jump;

				if (start.y < 0) break;
			}
		}

		cv::Point translate_coordinates(double x, double y)
		{
			cv::Point origin(origin_offset.x() + x * meter_scale,
				(matx - 1) - origin_offset.y() - y * meter_scale);
			return origin;
		}

		void plot_point(double x, double y, cv::Scalar color)
		{
			cv::Point origin = translate_coordinates(x, y);
			cv::drawMarker(test_mat, origin, color, cv::MarkerTypes::MARKER_CROSS);

			cv::namedWindow(chart_ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(chart_ident, test_mat);
		}

		void plot_line_point(double x, double y, cv::Scalar color)
		{
			cv::Point origin = translate_coordinates(x, y);
			cv::drawMarker(test_mat, origin, color, cv::MarkerTypes::MARKER_CROSS, 1);

			cv::namedWindow(chart_ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(chart_ident, test_mat);
		}

		void plot_and_connect(double x1, double y1, double x2, double y2, cv::Scalar color)
		{
			cv::Point p1 = translate_coordinates(x1, y1);
			cv::Point p2 = translate_coordinates(x2, y2);

			cv::drawMarker(test_mat, p1, color, cv::MarkerTypes::MARKER_SQUARE);
			cv::drawMarker(test_mat, p2, color, cv::MarkerTypes::MARKER_SQUARE);

			cv::line(test_mat, p1, p2, color, 1, cv::LINE_AA);

			cv::namedWindow(chart_ident, cv::WINDOW_AUTOSIZE);
			cv::imshow(chart_ident, test_mat);
		}

		void slope_intercept(double x_range, double b, double m)
		{
			for (double x = 0; x < x_range; x += 1) {
				plot_line_point(x, (m * x) + b, cv::Scalar(255, 0, 255));
			}
		}

		void quadratic_intercept(double x_range, double quadratic, double intercept)
		{
			for (double x = 0; x < x_range; x += 1) {
				plot_line_point(x, (quadratic * x * x + intercept), cv::Scalar(255, 0, 255));
			}
		}
	};
}

#endif 
