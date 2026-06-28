/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-15 Monday 22:53:30
 */

#ifndef CVTREESCALE_H
#define CVTREESCALE_H
#include <argparse/argparse.hpp>

#include "cvarray.h"
#include "cvmeth.h"
#include "marktree.h"
#include "treemeth.h"

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// read arguments
struct Args {
  string cvaName;
  string dmName;
  string treeName;
  string refdb;
  size_t k;
  size_t nboot;
  vector<string> flist;
  vector<CVGinfo> glist;
  double memorySize;

  CVmeth *cmeth;
  DistMeth4CVA *dmeth;
  TreeMeth *tmeth;

  Args(int, char **);
};

#endif
