/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to cite this work.
 * Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 * 
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:28
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 11:30:45
 */

#ifndef MKDB_H
#define MKDB_H

#include "kit.h"
#include "cvopts.h"
#include "stephandle.h"
#include <argparse/argparse.hpp>
using namespace std;

// read arguments
struct Args {
  string dmName;
  string refdm;
  vector<string> flist;
  vector<string> glist;
  vector<size_t> klist;
  float memorySize;

  CVOpts cvopt = {"faa", "", "Hao", 5, "", "Cosine"};
  StepHandle stephandle;

  Args(int, char **);
};
#endif
