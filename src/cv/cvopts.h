/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-04 21:36:04
 */

#ifndef CVOPTS_H
#define CVOPTS_H

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <sys/types.h>
#include <unordered_map>
#include <vector>

#include "aligncv.h"
#include "cv.h"
#include "cvarray.h"
#include "cvbundle.h"
#include "kit.h"

struct TriFileName {
  string cvfa, cvfb, smf;
  TriFileName() = default;
  TriFileName(const string &a, const string &b, const string &o)
      : cvfa(a), cvfb(b), smf(o){};
  friend ostream &operator<<(ostream &, const TriFileName &);
};

enum class RealType { FLOAT, DOUBLE };
struct CVOpts {
  string gtype = "faa";
  string cgfile = "";
  string cvmStr = "Hao";
  int kval = 6;
  string cvdir = "";
  string dsmStr = "Cosine";
  double epsilon = -1.0;
  string mtxdir = "";
  bool save = true;

  // set the cvname method
  void init(RealType rt = RealType::FLOAT);
  void setCVname();
  void setCVdir(const string &);
  function<string(const string &, int)> getCVname;
  void checkK(const vector<size_t> &) const;

  // calculate the cv for a file
  void calcCV(const string &, const vector<size_t> &, bool chk=true) const;
  void getCV(const string &, int &, CVvec &) const;
  // get the cv for a file
  size_t calcCVA(const string &) const;
  void getCVA(const string &, CVArray &) const;
  // get the cv bundle for a file
  void getCVB(const string &, CVBundle &) const;

  // setup the triangle file list
  void genTriFNList(const vector<string> &,
                    const vector<pair<size_t, size_t>> &pairs,
                    vector<TriFileName> &) const;
  string _smFN(const string &astr, const string &bstr) const;

  // initialize the CV system
  string info() const;
  string mtxsuf() const;
  string cvsuf() const;
  string outfn() const;
};
#endif
