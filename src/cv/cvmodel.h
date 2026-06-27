/*
 * Copyright (c) 2026
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2026-05-28 Thursday 21:04:02
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-02 Tuesday 20:50:27
 */

#ifndef CVMODEL_H
#define CVMODEL_H

#include <unordered_map>

#include "kstring.h"

typedef unordered_map<Kstr, double, Kstr_Hash> CVmap;
enum LPnorm { L0, L1, L2 };

struct CVModel {
  static enum LPnorm lp;
  static CVModel *ptr;
  static CVModel *init(const string &);

  int kmin = 1;
  int kmax = 14;

  // from genome to cv
  void checkK(size_t);

  // basic function for the method
  size_t count(const Genome &, size_t, CVmap &);
  size_t count(const Gene &, size_t, CVmap &);

  // virtual function for different
  virtual void cv(const Genome &, vector<pair<int, CVmap>> &) = 0;
  virtual void cv(const Gene &, vector<pair<int, CVmap>> &) = 0;
};

// son class for Hao method
struct HaoMethod : public CVModel {
  HaoMethod() { kmin = 3; };
  void cv(const Genome &, vector<pair<int, CVmap>> &) override;
  void cv(const Gene &, vector<pair<int, CVmap>> &) override;
  void markov(const CVmap &, const CVmap &, const CVmap &, double, CVmap &);

  template <typename T> void docv(const T &, vector<pair<int, CVmap>> &);
};

// son class for Li method
struct Counting : public CVModel {
  void cv(const Genome &, vector<pair<int, CVmap>> &) override;
  void cv(const Gene &, vector<pair<int, CVmap>> &) override;
};

#endif