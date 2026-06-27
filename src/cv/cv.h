/*
 * Copyright (c) 2025
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2025-12-06 Saturday 13:42:35
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 14:09:17
 */

#ifndef CV_H
#define CV_H

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <list>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include <zlib.h>

#include "align.h"
#include "cvmodel.h"
#include "kstring.h"
#include "similarity.h"

using namespace std;

typedef pair<Kstr, double> CVdim;

struct CVvec {
  static Similarity<double> *dsm;
  vector<CVdim> vec;
  double norm;

  CVvec() : norm(0.0){};
  CVvec(size_t n) : vec(n), norm(0.0){};
  CVvec(const string &f) { read(f); };
  CVvec(CVmap &cm) { init(cm); };
  CVvec(const vector<Kstr> &vk, double val = 1.0) { init(vk, val); };
  void init(CVmap &cm);
  void init(const vector<Kstr> &vk, double val);

  vector<CVdim>::iterator begin() { return vec.begin(); };
  vector<CVdim>::iterator end() { return vec.end(); };
  vector<CVdim>::const_iterator begin() const { return vec.begin(); };
  vector<CVdim>::const_iterator end() const { return vec.end(); };

  size_t size() const { return vec.size(); };
  void clear() {
    vec.clear();
    norm = 0.0;
  };
  void setNorm() { setNorm(CVModel::lp); };
  void setNorm(enum LPnorm);
  void normalize();
  CVmap toMap();
  vector<Kstr> toVK();

  void get(const string &, int, bool save = true);
  void get(const string &, bool save = true);
  void calc(const string&, int);
  void calc(const string &);
  void write(const string &);
  string read(const string &);

  // get the distance between two CV
  float calcDist(const CVvec &) const;

  friend ostream &operator<<(ostream &, const CVvec &);
};

size_t cvsize(const string &);
#endif // CV_H