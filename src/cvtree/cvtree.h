/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 11:16:50
 */

#ifndef CVTREE_H
#define CVTREE_H

#include "cvopts.h"
#include "stephandle.h"
#include "kit.h"
#include "marktree.h"
#include "sampling.h"
#include "treemeth.h"
#include <argparse/argparse.hpp>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// read arguments
struct Args {
  CVOpts cvopt = {"faa", "", "Hao", 5, "", "Cosine"};
  string dmName, treeName;
  string refdm;
  vector<string> glist;
  vector<string> flist;
  vector<string> blist;
  vector<size_t> klist;
  StepHandle stephandle;
  float memorySize;
  TreeMeth *tmeth;
  SampleMeth *smeth;

  Args(int, char **);
};

void maintree(Args &);
void doSampleTest(Args &);

void initDMs(const vector<size_t> &, const vector<string> &, const string &,
             vector<pair<size_t, Mdist>>&);
void getCVs(const CVOpts&, const vector<string> &,
            const vector<pair<size_t, Mdist>> &);
void getDM(StepHandle &, const CVOpts&, const vector<string> &, const string &,
           pair<size_t, Mdist> &);
void getTree(TreeMeth *, const string &, pair<size_t, Mdist> &);
void bootTree(const string&, const string&, const vector<string>&);

#endif
