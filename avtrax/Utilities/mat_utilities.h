/*
 * mat_utilities.h
 *
 *  Created on: Mar 30, 2019
 *      Author: alexander
 */

#ifndef UTILITIES_MAT_UTILITIES_H_
#define UTILITIES_MAT_UTILITIES_H_

#include <opencv2/core.hpp>
#include <opencv2/core/mat.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>
#include <opencv2/core/mat.hpp>


#include "random_source_wrapper.h"
#include "DBG.h"

namespace owj{

void draw_line(cv::Mat* source, cv::Point start, cv::Point end, int thickness, cv::Scalar color)
{
	if (source) {
		cv::line(*source, start, end, color, thickness, 8);
	}
}

void draw_horizontal_line(cv::Mat* source, uint16_t y_offset, int thickness, cv::Scalar color)
{
	if (source) {
		if (y_offset < source->rows) {
			cv::Point start(0,            y_offset);
			cv::Point end  (source->cols, y_offset);
			cv::line(*source, start, end, color, thickness, 8);
		} else {
			DBGLN("y-offset out of range: %i", y_offset);
		}
	} else {
		DBGLN("null pointer to source");
	}
}

void draw_vertical_line(cv::Mat* source, uint16_t x_offset, int thickness, cv::Scalar color)
{
	if (source) {
		if (x_offset < source->cols) {
			cv::Point start(x_offset,            0);
			cv::Point end  (x_offset, source->rows);
			cv::line(*source, start, end, color, thickness, 8);
		} else {
			DBGLN("x-offset out of range: %i", x_offset);
		}
	} else {
		DBGLN("null pointer to source");
	}
}

template<typename _MatType>
void randomize_mat_grid(owj::mat_grid<_MatType>& grid)
{
	for(uint16_t i=0; i<grid.rows(); i++) {
		for(uint16_t o=0; o<grid.columns(); o++) {

		}
	}
}

void generic_overwrite_region(cv::Mat* destination, cv::Mat* subregion, const uint16_t x_offset, const uint16_t y_offset)
{
	// Ensure integrity of pointers to source/destination mats
	if (destination && subregion) {
		// Ensure x-direction offset does not shift region to be inserted outside of source mat
		if ((int32_t)x_offset + (int32_t)subregion->cols < destination->cols) {
			// Ensure y-direction offset does not shift region to be inserted outside of source mat
			if ((int32_t)y_offset + (int32_t)subregion->rows < destination->rows) {
				subregion->copyTo((*destination)(cv::Rect(x_offset, y_offset, subregion->cols, subregion->rows)));

			} else {
				DBGLN("y-direction offset shifts region to be inserted beyond source mat %i", y_offset);
			}
		} else {
			DBGLN("x-direction offset shifts region to be inserted beyond source mat %i", x_offset);
		}
	} else {
		DBGLN("null pointer to source mat");
	}
}

cv::Mat* generic_extract_region(cv::Mat* associated_mat, const uint16_t xstart, const uint16_t xend, const uint16_t ystart, const uint16_t yend)
{
	cv::Mat* bret = new cv::Mat(cv::Mat::zeros(10, 10, 1));
	// Ensure integrity of pointer to source mat
	if (associated_mat) {
		// Specified x-arguments are in the correct order and resulting interval fits within source mat
		if (((int32_t)xend - (int32_t)xstart) > 0 && (xend < associated_mat->cols)) {
			// Specified y-arguments are in the correct order and resulting interval fits within source mat
			if (((int32_t)yend - (int32_t)ystart) > 0 && yend < associated_mat->rows) {

				cv::Mat* ret = new cv::Mat((xend - xstart) + 1, (yend - ystart) + 1, associated_mat->type());
				/* --------------------------------------- ^^^ ---------------- ^^^ -------------
				 * These are needed because the difference between xstart and xend (or the other pair) is not the same as the (inclusive) count
				 * of all the values between them. For example, 7-4 is 3, but there are 4 values between 7-4 (7, 6, 5, 4).
				 * ------------ -------------------------------------------------------------- */

				cv::Range xrange(xstart, xend);
				cv::Range yrange(ystart, yend);
				*ret = (*associated_mat)(yrange, xrange);

				delete bret;
				return ret;
			} else {
				DBGLN("specified y-arguments (%i, %i) incorrectly ordered and/or resulting interval not within source mat", ystart, yend);
			}
		} else {
			DBGLN("specified x-arguments (%i, %i) incorrectly ordered and/or resulting interval not within source mat", xstart, xend);
		}
	} else {
		DBGLN("null pointer to source mat");
	}
	return bret;
}

double width_height_ratio(cv::Mat* source)
{
	if (source) {
		if (source->rows > 0) {
			return ((double)source->cols / (double)source->rows);

		} else {
			DBGLN("WHR undefined for rows=0");
			return 1;
		}
	} else {
		DBGLN("null pointer to source mat");
		return 1;
	}
}
double WHR(cv::Mat* source) { return width_height_ratio(source); }

uint16_t width_at_different_height(cv::Mat* source, uint16_t height)
{
	if (source) {
		//DBGLN("WHR/H: %f, %i", WHR(source), height);
		//DBGLN("source R/C: %i, %i", source->rows, source->cols);
		return (uint16_t)(WHR(source) * (double)height);

	} else {
		DBGLN("null pointer to source mat");
		return 0;
	}
}
uint16_t WADH(cv::Mat* s, uint16_t h) { return width_at_different_height(s, h); }

uint16_t height_at_different_width(cv::Mat* source, uint16_t width)
{
	if (source) {
		//DBGLN("WHR/W: %f, %i", WHR(source), width);
		//DBGLN("source R/C: %i, %i", source->rows, source->cols);
		return (uint16_t)((1/WHR(source)) * (double)width);

	} else {
		DBGLN("null pointer to source mat");
		return 0;
	}
}
uint16_t HADW(cv::Mat* s, uint16_t w) { return height_at_different_width(s, w); }

cv::Rect calc_rect_from_height_whr(uint16_t rect_height, double whr)
{
	return cv::Rect(0, 0, (uint16_t)((double)rect_height * whr), rect_height);
}

cv::Rect calc_sample_rect_from_rc(uint16_t rows, uint16_t cols)
{
	return cv::Rect(0, 0, (uint16_t)((double)rows * 0.30), (uint16_t)((double)cols * 0.15));
}

template<typename _MatType, int _MatChannels>
bool is_mat_blank(cv::Mat* src, cv::Vec<_MatType, _MatChannels> blank_element_example, int threshold)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	uint16_t v=0;
	for (uint16_t i=0; i<src->rows; i++) {
		for (uint16_t o=0; o<src->cols; o++) {
			EV a = src->at<EV>(i, o);

			if(a != blank_element_example) v++;
		}
	}

	const uint16_t a = src->rows * src->cols;
	double vd = ((double)100 / (double)a) * (double)v;
	//DBGLN("VD is %f", vd);

	//DBGLN("v / threshold: %i, %i", (uint16_t)vd, threshold);
	if( (uint16_t)vd < threshold) {
		return true;
	} else return false;
}

template<typename _MatType, int _MatChannels>
cv::Vec<_MatType, _MatChannels> get_pixel(cv::Mat* src, uint16_t row, uint16_t col)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;
	EV a = src->at<EV>(row, col);

	return a;
}

template<typename _MatType, int _MatChannels>
cv::Vec<_MatType, _MatChannels> color_pixel_search(cv::Mat* src)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	int16_t search_row = src->rows/2;
	int16_t search_column = src->cols/2;

	while (search_row > 0) {
		EV a = src->at<EV>(search_row, search_column);

		if (a != EV(0  ,   0,   0, 255)
		&& a !=  EV(255, 255, 255, 255)
		){
			return a;
		}

		search_row--;
	}

	return src->at<EV>(5, 5);
}

template<typename _MatType, int _MatChannels>
cv::Vec<_MatType, _MatChannels> most_common_pixel_search(cv::Mat* src)
{
	if (src) {
		typedef cv::Vec<_MatType, _MatChannels> EV;
		std::vector<std::pair<EV, uint16_t>> detected_colors;

		for (uint16_t i = 0; i < src->rows; i++) {
			for (uint16_t o = 0; o < src->cols; o++) {
				EV a = src->at<EV>(i, o);

				// Only sample color if a is not a pure white/black pixel
				if (a != EV(0, 0, 0, 255)
				&&	a != EV(255, 255, 255, 255)
				){
					bool f = false;
					for (uint16_t p = 0; p < detected_colors.size(); p++) {
						if (a == detected_colors[p].first) {
							detected_colors[p].second++;
							f = true;
							break;
						}
					}

					if (!f) {
						std::pair<EV, uint16_t> local_pair;
						local_pair.first = a;
						local_pair.second = 1;
						detected_colors.push_back(local_pair);
					}
				}
			}
		}

		uint16_t max_index = 0;
		uint16_t max = 0;
		for (uint16_t i = 0; i < detected_colors.size(); i++) {
			if (detected_colors[i].second > max) {
				max_index = i;
				max = detected_colors[i].second;
			}
		}

		if (max_index < detected_colors.size()) {
			return detected_colors[max_index].first;

		} else {
			return EV(0, 0, 0, 255);
		}

	} else {
		DBGLN("null pointer to source mat");
	}
}

template<typename _MatType, int _MatChannels>
void blankify_mat(cv::Mat* target)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	for (uint16_t i = 0; i < target->rows; i++) {
		for (uint16_t o = 0; o < target->cols; o++) {
			EV a = EV(255, 255, 255, 255);
			target->at<EV>(i, o) = a;	
		}
	}
}

template<typename _MatType, int _MatChannels>
cv::Mat_<cv::Vec<_MatType, _MatChannels>> borderify_mat(cv::Mat_<cv::Vec<_MatType, _MatChannels>>* src, 
	                                                    double scale
                                                        )
{
	uint16_t n_rows = (uint16_t)((double)src->rows * scale);
	const uint16_t row_difference = src->rows - n_rows;
	cv::Range row_range((row_difference / 2), n_rows + (row_difference / 2));

	uint16_t n_cols = (uint16_t)((double)src->cols * scale);
	const uint16_t col_difference = src->cols - n_cols;
	cv::Range col_range((col_difference / 2), n_cols + (col_difference / 2));

	cv::Mat_<cv::Vec<_MatType, _MatChannels>> ret = (*src)( row_range, col_range);
	owj::blankify_mat<_MatType, _MatChannels>(&ret);
	return ret;
}

template<typename _MatType, int _MatChannels>
cv::Rect spiral_blank_region_search(cv::Mat* base,
									cv::Rect sample,
									cv::Vec<_MatType, _MatChannels> blank_element_example)
{
	if (!base) {
		DBGLN("null pointer to base mat");
		return sample;
	}

	if (sample.height < base->rows && sample.width < base->cols) {

		cv::Rect search_area(0, 0, base->cols-1, base->rows-1);
		DBGLN("Search area r/c: %i, %i (Mat r/c: %i, %i)", search_area.height, search_area.width, base->rows, base->cols);

		cv::namedWindow("Progress", cv::WINDOW_AUTOSIZE);
		cv::Mat* sprev;

		while(1) {
			sprev = new cv::Mat(base->clone());

		//	DBGLN("--------");
			// Top
			uint16_t xs_top = search_area.x;
			uint16_t xe_top = (search_area.x + search_area.width) - sample.width;

			owj::draw_line(sprev, cv::Point(xs_top, search_area.y), cv::Point(xe_top, search_area.y), 2, cv::Scalar(1, 255, 1));

			for(uint16_t x = xs_top; x<xe_top; x++) {
			//	DBGLN("--------");
				cv::Rect local_sample(x, search_area.y, sample.width, sample.height);

				cv::Mat* lprev = new cv::Mat(sprev->clone());
				cv::rectangle(*lprev, local_sample, 2, 0, 0);
				//imshow("Progress", *lprev);
				//cv::waitKey(5);

				cv::Mat* ex = owj::generic_extract_region(base,
						                                  local_sample.x,
														  local_sample.x + local_sample.width,
														  local_sample.y,
														  local_sample.y + local_sample.height);

				if (is_mat_blank<_MatType, _MatChannels>(ex, blank_element_example, 10)) {
					return cv::Rect(x, search_area.y, sample.width, sample.height);
				}
				delete lprev;
			}
			// Right
			uint16_t ys_right = search_area.y;
			uint16_t ye_right = (search_area.y + search_area.height) - sample.height;
			const uint16_t srhx = (search_area.x + search_area.width - 1) - sample.width;

			owj::draw_line(sprev, cv::Point(srhx, ys_right), cv::Point(srhx, ye_right), 2, cv::Scalar(1, 255, 1));

			for(uint16_t y = ys_right; y<ye_right; y++) {
				cv::Rect local_sample(srhx, y, sample.width, sample.height);

				cv::Mat* lprev = new cv::Mat(sprev->clone());
				cv::rectangle(*lprev, local_sample, 2, 0, 0);
				//imshow("Progress", *lprev);
				//cv::waitKey(5);

				cv::Mat* ex = owj::generic_extract_region(base,
										                  local_sample.x,
														  local_sample.x + local_sample.width,
														  local_sample.y,
														  local_sample.y + local_sample.height);

				if (is_mat_blank<_MatType, _MatChannels>(ex, blank_element_example, 10)) {
					//return cv::Rect(srhx, y, sample.width, sample.height);
					return local_sample;
				}
				delete lprev;
			}
			// Bottom
			uint16_t xs_bottom = xe_top;
			uint16_t xe_bottom = xs_top;
			const uint16_t lxy = search_area.y + search_area.height - sample.height - 1;

			owj::draw_line(sprev, cv::Point(xe_bottom, lxy), cv::Point(xs_bottom, lxy), 2, cv::Scalar(1, 255, 1));

			for (uint16_t x=xs_bottom; x>xe_bottom; x--) {
				cv::Rect local_sample(x, lxy, sample.width, sample.height);

				cv::Mat* lprev = new cv::Mat(sprev->clone());
				cv::rectangle(*lprev, local_sample, 2, 0, 0);
				//imshow("Progress", *lprev);
				//cv::waitKey(5);

				cv::Mat* ex = owj::generic_extract_region(base,
										                  local_sample.x,
														  local_sample.x + local_sample.width,
														  local_sample.y,
														  local_sample.y + local_sample.height);
				if (is_mat_blank<_MatType, _MatChannels>(ex, blank_element_example, 10)) {
					return cv::Rect(x, lxy, sample.width, sample.height);
				}
				delete lprev;
			}

			//Left
			uint16_t ys_left = lxy;
			uint16_t ye_left = search_area.y;

			owj::draw_line(sprev, cv::Point(search_area.x, ys_left), cv::Point(search_area.x, ye_left), 2, cv::Scalar(1, 255, 1));

			for (uint16_t y=ys_left; y>ye_left; y--) {
				cv::Rect local_sample(search_area.x, y, sample.width, sample.height);

				cv::Mat* lprev = new cv::Mat(sprev->clone());
				cv::rectangle(*lprev, local_sample, 2, 0, 0);
				//imshow("Progress", *lprev);
				//cv::waitKey(5);

				cv::Mat* ex = owj::generic_extract_region(base,
										                  local_sample.x,
														  local_sample.x + local_sample.width,
														  local_sample.y,
														  local_sample.y + local_sample.height);
				if (is_mat_blank<_MatType, _MatChannels>(ex, blank_element_example, 10)) {
					return cv::Rect(search_area.x, lxy, sample.width, sample.height);
				}
			delete lprev;
			}

			// Shrink search area

			if(((sample.width*2) > search_area.width) || (sample.height*2) > (search_area.height)) {
				return sample;

			} else {
				const uint16_t nsx = search_area.x + (sample.width);
				const uint16_t nsy = search_area.y + (sample.height);
				const uint16_t nsw = search_area.width - (sample.width * 2);
				const uint16_t nsh = search_area.height - (sample.height * 2);

				search_area.x = nsx;
				search_area.y = nsy;
				search_area.width = nsw;
				search_area.height = nsh;
			}
			delete sprev;
		}
	}

	return sample;
}

/*
 * Finds first column from a location where the percentage of the number of elements differing from
 * blank_element_example is greater than threshold.
 * --------------------------------------------------------------------------- */
template<typename _MatType, int _MatChannels>
uint16_t vertical_tripwire( cv::Mat* image,
		                    cv::Vec<_MatType, _MatChannels> blank_element_example,
							uint16_t start,
							int16_t step,
							uint8_t threshold)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	while (0 <= start && start <= image->cols) {
		int16_t acc=0;
		for (uint16_t i=0; i<image->rows; i++) {
			EV a = image->at<EV>(i, start);
			uint8_t deviation = 1;

			for (uint8_t o = 0; o<_MatChannels; o++) {
				if (a[o] != blank_element_example[o]) {
					deviation++;
				}
			}
			if (deviation > (_MatChannels-1)) {
				acc++;
			}
		}

		if (((float)acc / image->rows) > ((float)threshold / 100)) {
			//owj::draw_vertical_line(image, start, 3, cv::Scalar(1, 255, 1, 255));
			return start;
		}

		start += step;
	}

	return 0;
}

/*
 * Same as above, except each row (rather than column) is the area of focus.
 * --------------------------------------------------------------------------- */
template<typename _MatType, int _MatChannels>
uint16_t horizontal_tripwire(cv::Mat* image,
		                   cv::Vec<_MatType, _MatChannels> blank_element_example,
						   uint16_t start,
						   int16_t step,
						   uint8_t threshold)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	while (0 <= start && start < image->rows) {
		int16_t acc=0;
		for (uint16_t i=0; i<image->cols; i++) {
			EV a = image->at<EV>(start, i);
			uint8_t deviation = 0;
			for (uint8_t o = 0; o<_MatChannels; o++) {
				if (a[o] != blank_element_example[o]) {
					deviation++;
				}
			}
			if (deviation > (_MatChannels-1)) acc++;
		}

		if (((float)acc / image->cols) > ((float)threshold / 100)) {
			//owj::draw_horizontal_line(image, start, 3, cv::Scalar(1, 1, 255, 255));
			return start;
		}

		start += step;
	}

	DBGLN("horizontal tripwire reaching end");
	return 0;
}

template<typename _VecType, int _VecChannels>
cv::Vec<_VecType, _VecChannels> digit_to_color(uint8_t digit)
{
	//DBGLN("Digit: %i", digit);
	cv::Vec<_VecType, _VecChannels> ret;
	//ret[3] = 255;

	if (digit == 0) { ret[0] =   0; ret[1] =   0; ret[2] =   0; }
	if (digit == 1) { ret[0] = 190; ret[1] = 190; ret[2] = 190; }
	if (digit == 2) { ret[0] = 255; ret[1] = 226; ret[2] = 197; }
	if (digit == 3) { ret[0] =  47; ret[1] = 249; ret[2] = 251; }
	if (digit == 4) { ret[0] =  32; ret[1] = 209; ret[2] = 250; }
	if (digit == 5) { ret[0] =  23; ret[1] =  25; ret[2] = 247; }
	if (digit == 6) { ret[0] = 124; ret[1] =   9; ret[2] = 113; }
	if (digit == 7) { ret[0] = 241; ret[1] = 221; ret[2] = 235; }
	if (digit == 8) { ret[0] = 151; ret[1] =   0; ret[2] =   7; }
	if (digit == 9) { ret[0] = 173; ret[1] = 255; ret[2] =  81; }

	return ret;
}

template<typename _VecType, int _VecChannels>
cv::Scalar_<_VecType> int_to_color(uint16_t input)
{
	cv::Scalar_<_VecType> ret;
	ret[3] = 255;

	uint16_t  acc_b = 0;
	uint16_t  acc_g = 0;
	uint16_t  acc_r = 0;
	for (uint8_t i=0; i<owj::get_size(input); i++) {
		cv::Vec<_VecType, _VecChannels> lv = owj::digit_to_color<_VecType, _VecChannels>(extract_digit(input, i));

		acc_b += lv[0];
		acc_g += lv[1];
		acc_r += lv[2];
	}

	uint16_t input_size = owj::get_size(input);
	if (input_size == 0) input_size = 1;

	ret[0] = acc_b / input_size;
	ret[1] = acc_g / input_size;
	ret[2] = acc_r / input_size;

	return ret;
}

template<typename _VecType, int _VecChannels>
cv::Scalar_<_VecType> many_digits_to_color(std::vector<uint8_t> digits)
{
	cv::Scalar_<_VecType> ret;
	ret[3] = 255;

	uint16_t  acc_b = 0;
	uint16_t  acc_g = 0;
	uint16_t  acc_r = 0;

	for (uint8_t i=0; i<digits.size(); i++) {
			cv::Vec<_VecType, _VecChannels> lv = owj::int_to_color<_VecType, _VecChannels>(extract_digit(digits[i], i));
			acc_b += lv[0];
			acc_g += lv[1];
			acc_r += lv[2];
	}

	ret[0] = acc_b / digits.size();
	ret[1] = acc_g / digits.size();
	ret[2] = acc_r / digits.size();

	return ret;
}

template<typename _MatType, int _MatChannels>
void import_primary_channels(cv::Mat_<cv::Vec<_MatType, _MatChannels>>* alpha_mat, cv::Mat* import_source)
{
	if (!alpha_mat || !import_source) {
		DBGLN("null pointer to one or more argument mats");
		return;
	}

	if (alpha_mat->rows != import_source->rows || alpha_mat->cols != import_source->cols) {
		DBGLN("Column/row mismatch between import and destination mats");
		return;
	}

	if (_MatChannels == import_source->channels()) {
		typedef cv::Vec<_MatType, _MatChannels> EV;
		typedef cv::Vec<_MatType, _MatChannels> SE;

		for (uint16_t i = 0; i < alpha_mat->rows; i++) {
			for (uint16_t o = 0; o < alpha_mat->cols; o++) {
				EV a(0, 0, 0, 255);
				SE b = import_source->at<SE>(i, o);
				a[0] = b[0];
				a[1] = b[1];
				a[2] = b[2];

				alpha_mat->at<EV>(i, o) = a;
			}
		}
	}
	else {
		typedef cv::Vec<_MatType, _MatChannels> EV;
		typedef cv::Vec<_MatType, _MatChannels - 1> SE;

		for (uint16_t i = 0; i < alpha_mat->rows; i++) {
			for (uint16_t o = 0; o < alpha_mat->cols; o++) {
				EV a(0, 0, 0, 255);
				SE b = import_source->at<SE>(i, o);
				a[0] = b[0];
				a[1] = b[1];
				a[2] = b[2];

				alpha_mat->at<EV>(i, o) = a;
			}
		}
	}
}

template<typename _MatType, int _MatChannels>
cv::Mat_<cv::Vec<_MatType, _MatChannels>> adaptive_mat_load(std::string path)
{
	cv::Mat raw_import = cv::imread(path, cv::IMREAD_UNCHANGED);

	cv::Mat_<cv::Vec<_MatType, _MatChannels>> ret(
			cv::Mat_<cv::Vec<_MatType, _MatChannels>>::zeros(raw_import.rows,
															 raw_import.cols
			                                                 )
			                                     );

	owj::import_primary_channels<_MatType, _MatChannels>(&ret, &raw_import);

	return ret;
}

template<typename _MatType, int _MatChannels>
cv::Mat_<cv::Vec<_MatType, _MatChannels>> blank_mat(uint16_t rows, uint16_t cols)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;
	cv::Mat_<EV> ret(rows, cols);

	for (uint16_t i = 0; i < ret.rows; i++) {
		for (uint16_t o = 0; o < ret.cols; o++) {
			EV a(255, 255, 255, 255);
			ret.at<EV>(i, o) = a;
		}
	}

	return ret;
}

template<typename _MatType, int _MatChannels>
cv::Mat_<cv::Vec<_MatType, _MatChannels>> blank_mat(uint16_t rows, uint16_t cols, double scale)
{
	rows = (uint16_t)((double)rows * scale);
	cols = (uint16_t)((double)cols * scale);

	typedef cv::Vec<_MatType, _MatChannels> EV;
	cv::Mat_<EV> ret(rows, cols);

	for (uint16_t i = 0; i < ret.rows; i++) {
		for (uint16_t o = 0; o < ret.cols; o++) {
			EV a(255, 255, 255, 255);
			ret.at<EV>(i, o) = a;
		}
	}

	return ret;
}

template<typename _VecType, int _VecChannels>
	std::vector<cv::Vec<_VecType, _VecChannels>> round_to_interval(std::vector<std::vector<cv::Vec<_VecType, _VecChannels>>> intervals,
			          	  	  	  	  	    uint16_t total_size,
										    uint16_t divisions
										    )
{
	std::vector<cv::Vec<_VecType, _VecChannels>> ret;
	const uint16_t interval_size = total_size / divisions;


	uint16_t riser = interval_size;
	uint16_t i=0;
	while (riser <= total_size) {

		DBGLN("Riser: %i", riser);

		uint16_t sum = 0;
		for (uint16_t o=0; o<=i; o++) {
			for (uint16_t p=0; p<intervals[o].size(); p++) {
				sum++;
			}
		}

		if (riser < sum) {
			ret.push_back(intervals[i][0]);
		}

		if (riser > sum && riser-interval_size < sum) {
			if (riser-sum > sum - (riser - interval_size)) {
				ret.push_back(intervals[i+1][0]);
			} else {
				ret.push_back(intervals[i][0]);
			}
			i++;
		}

		riser += interval_size;
	}
//	ret.push_back(intervals[intervals.size()-1][0]);

	return ret;
}

template<typename _MatType, int _MatChannels>
void post_process(cv::Mat* src)
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	uint16_t v=0;
	for (uint16_t i=0; i<src->rows; i++) {
		for (uint16_t o=0; o<src->cols; o++) {
			EV a = src->at<EV>(i, o);

			if (a[3] != 255){
				a[3] = 255;
			}

			(src->at<EV>(i, o)) = a;
		}
	}

}


template<typename _MatType, int _MatChannels>
void chroma_key(cv::Mat* src, 
	            cv::Vec<_MatType, _MatChannels> target, 
	            cv::Vec<_MatType, _MatChannels> replacement )
{
	typedef cv::Vec<_MatType, _MatChannels> EV;

	uint16_t v = 0;
	for (uint16_t i = 0; i < src->rows; i++) {
		for (uint16_t o = 0; o < src->cols; o++) {
			EV a = src->at<EV>(i, o);

			if (a == target) {
				a = replacement;
			}

			(src->at<EV>(i, o)) = a;
		}
	}

}

template<typename _VecType, int _VecChannels>
std::string get_name_for_color(cv::Vec<_VecType, _VecChannels> px)
{
	if (px[0] < 10
	&&  px[1] < 10
    &&  px[2] < 10
	){ return "Black"; }

	if (px[0] <= 255 && px[0] >= 240 
	&&  px[1] <= 10  && px[1] >= 240
    &&  px[2] <= 10  && px[2] >= 240
	){ return "White"; }

	if (px[0] <= 10
	&&  px[1] <= 10  
    &&  px[2] <= 255  && px[2] >= 240
	){ return "Red"; }

	if (px[0] <= 30 && px[0] >= 0 
	&&  px[1] <= 200  && px[1] >= 100
    &&  px[2] <= 255  && px[2] >= 230
	){ return "Orange"; }

	if (px[0] <= 10 && px[0] >= 0 
	&&  px[1] <= 255  && px[1] >= 190
    &&  px[2] <= 255  && px[2] >= 240
	){ return "Yellow"; }

	if (px[0] <= 100 && px[0] >= 0 
	&&  px[1] <= 255  && px[1] >= 230
    &&  px[2] <= 100  && px[2] >= 0
	){ return "Green"; }

	if (px[0] <= 255 && px[0] >= 240 
	&&  px[1] <= 255  && px[1] >= 0
    &&  px[2] <= 100  && px[2] >= 0
	){ return "Blue"; }

	if (px[0] <= 255 && px[0] >= 220 
	&&  px[1] <= 100  && px[1] >= 0
    &&  px[2] <= 255  && px[2] >= 0
	){ return "Purple"; }

	DBGLN("%i %i %i", px[0], px[1], px[2]);
	cv::waitKey(2000);

	return "Unidentifiable";
}

std::vector<std::string> split_string(std::string s)
{
	std::vector<std::string> ret;
	for(uint16_t i=0; i<s.size(); i++) {
		const uint16_t ri = s.size() - (1 + i);
		char lc = s[ri];
		std::string ls;
		ls.push_back(lc);
		ret.push_back(ls);
	}

	return ret;
}

}

#endif /* UTILITIES_MAT_UTILITIES_H_ */
