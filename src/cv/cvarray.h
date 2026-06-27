/*
 * Copyright (c) 2022
 * Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-11-25 11:34:53
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 14:10:44
 */

#ifndef CVARRAY_H
#define CVARRAY_H

#include <tuple>
#include <unordered_map>
#include <vector>

#include "cvbundle.h"
#include "karray.h"
#include "kit.h"
#include "rectangleMatrix.h"
#include "similarity.h"
#include "triangleMatrix.h"

using namespace std;

struct Kblock {
  vector<Kitem>::const_iterator _begin;
  vector<Kitem>::const_iterator _end;

  Kblock() = default;
  Kblock(vector<Kitem>::const_iterator b, vector<Kitem>::const_iterator e)
      : _begin(b), _end(e){};

  vector<Kitem>::const_iterator begin() const { return _begin; };
  vector<Kitem>::const_iterator end() const { return _end; };
  size_t size() const { return _end - _begin; }
};

struct CVAinfo {
  size_t nCV;
  size_t nKstr;
  size_t nItem;

  CVAinfo() = default;
  CVAinfo(size_t nc, size_t nk, size_t ni) : nCV(nc), nKstr(nk), nItem(ni){};
  CVAinfo(const CVAinfo &rhs)
      : nCV(rhs.nCV), nKstr(rhs.nKstr), nItem(rhs.nItem){};
  CVAinfo(const string &fn) { read(fn); };
  void read(const string &);
  friend ostream &operator<<(ostream &, const CVAinfo &);
};

struct CVArray {
  static Similarity<float> *dsm;
  vector<KdimInfo> kdi;
  vector<Kitem> data;
  vector<float> norm;

  CVArray() = default;
  CVArray(const CVArray &rhs) : kdi(rhs.kdi), data(rhs.data), norm(rhs.norm){};
  CVArray(const vector<CVmap> &cvs) { set(cvs); };
  CVArray(const CVBundle &cvs) { set(cvs); };
  CVArray(const string &fname){read(fname);}
  CVArray(const string &fname, enum LPnorm normType) { read(fname, normType); }

  void calc(const string &, int kval);
  // void set(const CVBundle &);
  // void set(const vector<CVmap> &);
  template <typename T> void set(const T &cvs) {
    // align kstr into map
    size_t nItem = 0;
    unordered_map<Kstr, vector<Kitem>, Kstr_Hash> khash;
    for (auto i = 0; i < cvs.size(); ++i) {
      for (const auto &cd : cvs[i]) {
        khash[cd.first].emplace_back(Kitem(i, cd.second));
        nItem++;
      }
    }
    vector<pair<Kstr, vector<Kitem>>> kvec = extractAndSort(khash);

    // set CVArray based on map
    kdi.reserve(kvec.size());
    data.reserve(nItem);
    for (auto &kar : kvec) {
      size_t ibeg = data.size();
      size_t iend = ibeg + kar.second.size();
      kdi.emplace_back(KdimInfo(kar.first, ibeg, iend));
      data.insert(data.end(), kar.second.begin(), kar.second.end());
    }

    // setup norm vector
    norm.resize(cvs.size());
    calcNorm();
  }

  // setup norm vector by CVdimInfo
  void setNorm(const vector<CVdimInfo> &);
  void setNorm(const vector<CVdimInfo> &, enum LPnorm);

  // calculate norm vector
  void calcNorm();
  void calcNorm(enum LPnorm);
  Kblock getKblock(size_t) const;

  void read(const string & fname) {read(fname, CVModel::lp);}
  void read(const string &, enum LPnorm);
  void write(const string &) const;
  vector<CVdimInfo> calcCVdimInfo() const;

  size_t cvSize() const { return norm.size(); }
  size_t kstrSize() const { return kdi.size(); }
  size_t itemSize() const { return data.size(); }
  string info() const;

  // get similarity
  // get the similarity matrix without give alignment
  void calcSim(const CVArray &, Mrectangle &) const;
  // get the similarity matrix with give alignment
  void calcSim(const CVArray &, const vector<pair<size_t, size_t>> &,
               Mrectangle &) const;
  // get the similarity matrix within a single CVArray
  void calcSim(Mtriangle &) const;

  friend ostream &operator<<(ostream &, const CVArray &);
};
#endif // !CVARRAY_H
