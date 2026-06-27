/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 14:10:17
 */

#include "cv.h"

Similarity<double> *CVvec::dsm = nullptr;
void CVvec::init(CVmap &cm) {
  // set vec
  vec = extractAndSort(cm);
  // set norm
  setNorm();
};

void CVvec::init(const vector<Kstr> &vk, double val) {
  vec.reserve(vk.size());
  for (const Kstr &k : vk)
    vec.push_back(CVdim(k, val));
}

CVmap CVvec::toMap() {
  CVmap cm(vec.begin(), vec.end());
  return cm;
}

vector<Kstr> CVvec::toVK() {
  vector<Kstr> vk;
  vk.reserve(vec.size());
  for (auto &c : vec)
    vk.push_back(c.first);
  return vk;
}

void CVvec::normalize() {
  for (auto &cd : vec)
    cd.second /= norm;
}

void CVvec::setNorm(enum LPnorm lp) {
  switch (lp) {
  case L0:
    norm = double(vec.size());
    break;
  case L1:
    norm = 0.0;
    for (auto &item : vec)
      norm += abs(item.second);
    break;
  case L2:
    norm = 0.0;
    for (auto &item : vec)
      norm += item.second * item.second;
    norm = sqrt(norm);
    break;
  }
}

void CVvec::calc(const string &fname, int k) {
  // read genomes
  Genome genome;
  readFasta(fname, genome);
  // get the cv in map format
  vector<pair<int, CVmap>> mcv{make_pair(k, CVmap())};
  CVModel::ptr->cv(genome, mcv);
  // convert CV map into CV vector
  init(mcv.front().second);
}

// write CV to binary gz file
void CVvec::write(const string &file) {
  unsigned long size = vec.size();

  gzFile fp;
  if ((fp = gzopen(file.c_str(), "wb")) == NULL) {
    cerr << "Error happen on write cvfile: " << file << endl;
    exit(1);
  }

  gzwrite(fp, &norm, sizeof(double));
  gzwrite(fp, &size, sizeof(unsigned long));
  gzwrite(fp, vec.data(), size * sizeof(CVdim));
  // for(const CVdim& s : cv)
  // 	gzwrite(fp, &s, sizeof(CVdim));

  // write Letter char set
  gzputs(fp, Letter::decMap.c_str());
  gzclose(fp);
}

// Read the cv from binary gz file
// read the cv from operation on the cv vector
// used for the distance calculate
string CVvec::read(const string &file) {
  gzFile fp;
  if ((fp = gzopen(file.c_str(), "rb")) == NULL) {
    cerr << "CV file not found: \"" << file << '"' << endl;
    exit(1);
  }

  // get the head (norm & size) of the cv file
  pair<double, size_t> tmp;
  long len = gzread(fp, (char *)&tmp, sizeof(CVdim));
  if (len != sizeof(CVdim)) {
    cerr << "Failed to read cv file " << file << endl;
    exit(10);
  }
  norm = sqrt(tmp.first);
  size_t size = tmp.second;

  // read the cv
  vec.resize(size);
  gzread(fp, (char *)vec.data(), size * sizeof(CVdim));

  // read char set
  string charSet;
  gzline(fp, charSet);
  gzclose(fp);

  return charSet;
}

float CVvec::calcDist(const CVvec &vb) const {
  vector<pair<size_t, size_t>> aln;
  alignSortVector(vec, vb.vec, aln);
  float sum = 0.0;
  for (auto &it : aln) {
    sum += dsm->calcDim(vec[it.first].second, vb.vec[it.second].second);
  }
  return dsm->dist(sum, norm, vb.norm);
}

ostream &operator<<(ostream &os, const CVvec &cv) {
  os << "CVvec: " << cv.size() << " dims, norm: " << cv.norm << endl;
  for (const CVdim &c : cv.vec)
    os << c.first << ':' << c.second << '\n';
  return os;
}

size_t cvsize(const string &filename) {
  gzFile fp;
  if ((fp = gzopen(filename.c_str(), "rb")) == NULL) {
    cerr << "CV file not found: \"" << filename << '"' << endl;
    exit(1);
  }

  double inner;
  gzread(fp, (char *)&inner, sizeof(double));
  size_t size;
  gzread(fp, (char *)&size, sizeof(size_t));
  gzclose(fp);

  return size * sizeof(CVdim);
};