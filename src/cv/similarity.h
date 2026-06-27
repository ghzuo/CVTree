/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 14:15:22
 */

#ifndef SIMILARITY_H
#define SIMILARITY_H

#include "cvmodel.h"
#include "kit.h"

using namespace std;

template <typename T> struct Similarity {
  // the create function
  static Similarity<T> *init(const string &);

  // scale the value at the end
  virtual T calcDim(T, T) = 0;
  virtual T sim(T, T, T) = 0;
  virtual T dist(T, T, T) = 0;
};

// ... son class for different method
// ... distance scaling at L2
template <typename T> struct Cosine : public Similarity<T> {
  T calcDim(T a, T b) override { return a * b; };
  T sim(T val, T aNorm, T bNorm) override {
    return 0.5 + 0.5 * val / (aNorm * bNorm);
  };
  T dist(T val, T aNorm, T bNorm) override {
    return 0.5 - 0.5 * val / (aNorm * bNorm);
  };
};

template <typename T> struct Euclidean : public Similarity<T> {
  T calcDim(T a, T b) override { return a * b; };
  T sim(T val, T aNorm, T bNorm) override {
    // for vector a{a1, a2, 0} and b{b1, 0, b3}
    // d^2 = (a1-b1)^2 + a2^2 + b3^2 = (a1^2 + a2^2) + (b1^2 + b3^2) - 2*a1*b1
    // d = sqrt(2 - 2 * a1 *b1)
    return 1 - 0.5 * sqrt(2 - 2 * val / (aNorm * bNorm));
  };
  T dist(T val, T aNorm, T bNorm) override {
    return sqrt(aNorm * aNorm + bNorm * bNorm - 2 * val);
  };
};

// ... distance scaling at L1
template <typename T> struct InterList : public Similarity<T> {
  T calcDim(T a, T b) override { return min(a, b); };
  T sim(T val, T aNorm, T bNorm) override {
    return 2.0 * val / (aNorm + bNorm);
  };
  T dist(T val, T aNorm, T bNorm) override {
    return 1.0 - 2.0 * val / (aNorm + bNorm);
  };
};

template <typename T> struct Min2Max : public Similarity<T> {
  T calcDim(T a, T b) override { return min(a, b); };
  T sim(T val, T aNorm, T bNorm) override {
    return val / (aNorm + bNorm - val);
  };
  T dist(T val, T aNorm, T bNorm) override {
    return 1.0 - val / (aNorm + bNorm - val);
  };
};

// ... distance scaling at L0
template <typename T> struct InterSet : public Similarity<T> {
  T calcDim(T a, T b) override { return 1.0; };
  T sim(T val, T aNorm, T bNorm) override { return val / sqrt(aNorm * bNorm); };
  T dist(T val, T aNorm, T bNorm) override {
    return 1.0 - val / sqrt(aNorm * bNorm);
  };
};

template <typename T> struct Dice : public Similarity<T> {
  T calcDim(T a, T b) override { return 1.0; };
  T sim(T val, T aNorm, T bNorm) override {
    return 2.0 * val / (aNorm + bNorm);
  };
  T dist(T val, T aNorm, T bNorm) override {
    return 1.0 - 2.0 * val / (aNorm + bNorm);
  };
};

template <typename T> struct ItoU : public Similarity<T> {
  T calcDim(T a, T b) override { return 1.0; };
  T sim(T val, T aNorm, T bNorm) override {
    return 2.0 * val / (aNorm + bNorm - val);
  };
  T dist(T val, T aNorm, T bNorm) override {
    return 1.0 - 2.0 * val / (aNorm + bNorm - val);
  };
};

// Explicit instantiation for double type
template <typename T>
Similarity<T> *Similarity<T>::init(const string &methStr) {
  Similarity<T> *ptr = nullptr;
  if (methStr == "Cosine") {
    ptr = new Cosine<T>();
    CVModel::lp = L2;
  } else if (methStr == "Euclidean") {
    ptr = new Euclidean<T>();
    CVModel::lp = L2;
  } else if (methStr == "InterList") {
    ptr = new InterList<T>();
    CVModel::lp = L1;
  } else if (methStr == "Min2Max") {
    ptr = new Min2Max<T>();
    CVModel::lp = L1;
  } else if (methStr == "InterSet") {
    ptr = new InterSet<T>();
    CVModel::lp = L0;
  } else if (methStr == "Jaccard" || methStr == "ItoU") {
    ptr = new ItoU<T>();
    CVModel::lp = L0;
  } else if (methStr == "Dice") {
    ptr = new Dice<T>();
    CVModel::lp = L0;
  } else {
    throw runtime_error("Unknow Distance Method: " + methStr);
  }
  return ptr;
}
#endif