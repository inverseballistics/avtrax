/*
 * mat_inspector.hpp
 *
 *  Created on: Apr 1, 2019
 *      Author: alexander
 */

#ifndef UTILITIES_MAT_INSPECTOR_HPP_
#define UTILITIES_MAT_INSPECTOR_HPP_

#include <cstdint>
#include <vector>
#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>
#include "opencv2/core/mat.hpp"


#include "../Utilities/random_source_wrapper.h"
#include "../Utilities/DBG.h"

namespace owj {

void mat_inspector(std::string window_prefix, cv::Mat* is)
{
	cv::namedWindow(window_prefix, cv::WINDOW_NORMAL);
	cv::imshow(window_prefix, *is);
	cv::waitKey(100);
	cv::waitKey(0);

	return;
}

void twomat_inspector(std::string window_prefix, cv::Mat* is1, cv::Mat* is2)
{
	std::string p1 = window_prefix + "1";
	std::string p2 = window_prefix + "2";

	cv::namedWindow(p1, cv::WINDOW_AUTOSIZE);
	cv::imshow(p1, *is1);
	cv::namedWindow(p2, cv::WINDOW_AUTOSIZE);
	cv::imshow(p2, *is2);

	cv::waitKey(5);

	return;
}

}



#endif /* UTILITIES_MAT_INSPECTOR_HPP_ */
