/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 11:20:54
 */

#ifndef STEPHANDLE_H
#define STEPHANDLE_H

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "aligncv.h"
#include "cv.h"
#include "distmatrix.h"
#include "info.h"
#include "memory.h"
#include "stringOpt.h"

using namespace std;

// read arguments
struct CVitem {
  size_t ndx;
  long nNAN;
  string fname;
  CVvec cv;

  CVitem() = default;
  CVitem(size_t i, const string &str) : ndx(i), nNAN(0), fname(str){};
  void fill() { cv.read(fname); };
  void clear() { cv.clear(); };
};

struct StepHandle {
  vector<CVitem> cvlist;
  vector<CVitem *> steplist;
  vector<CVitem *> restlist;
  float maxM;

  // the base function
  void setMaxMem(float, size_t, size_t);
  void setflist(const vector<string> &);

  // divided task in steps
  float setStep(const Mdist &);
  string infoStep(long, float);
  size_t length() const;
  void updateStep(const Mdist &);

  // execute calculation
  void fillBlock();
  void setdist4NAN(Mdist &, const CVitem &, const CVitem &);
  void calcInDist(Mdist &);
  void calcOutDist(Mdist &);
  void execute(const vector<string> &, Mdist &);
};
#endif