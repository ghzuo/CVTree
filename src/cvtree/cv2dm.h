/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to cite this work.
 * Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 * 
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 10:25:26
 */

#ifndef CV2DM_H
#define CV2DM_H

#include "cvopts.h"
#include "stephandle.h"
#include "kit.h"
#include <argparse/argparse.hpp>
using namespace std;

// read arguments
struct Args {
  CVOpts cvopt = {"faa", "", "Hao", 5, "", "Cosine"};
  StepHandle stephandle;
  string outfile, suffix, refdm;
  vector<string> flist;
  vector<string> glist;
  float maxM, memorySize;

  Args(int, char **);
};

#endif
