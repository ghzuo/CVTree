/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to cite this work.
 * Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 * 
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-02 Tuesday 20:42:55
 */

#ifndef G2CV_H
#define G2CV_H

#include "cvopts.h"
#include "info.h"
#include <argparse/argparse.hpp>

struct Args {
  CVOpts cvopt = {"faa", "", "Hao", 5, "", "Cosine"};
  vector<string> flist;
  vector<size_t> klist;

  Args(int, char **);
};

#endif
