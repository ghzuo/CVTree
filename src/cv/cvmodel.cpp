/*
 * Copyright (c) 2026
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2026-05-28 Thursday 21:04:39
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-02 Tuesday 20:51:11
 */

#include "cvmodel.h"

LPnorm CVModel::lp = L2;
CVModel *CVModel::ptr = nullptr;

CVModel *CVModel::init(const string &methStr) {
  // Don't recreat method
  if (ptr != nullptr)
    return ptr;

  if (methStr == "Hao") {
    ptr = new HaoMethod;
  } else if (methStr == "Count") {
    ptr = new Counting;
  } else {
    throw invalid_argument("Unknow CV Method: " + methStr);
  }

  ptr->kmax = Kstr::kmax();
  return ptr;
}

void CVModel::checkK(size_t k) {
  if (k < kmin || k > kmax) {
    throw invalid_argument("The range of k value is [" + to_string(kmin) + "," +
                           to_string(kmax) + "]");
  }
}

// count the kmers
size_t CVModel::count(const Genome &genome, size_t k, CVmap &cv) {
  size_t n(0);
  for (const auto &gene : genome) {
    // the number of kstring of the gene
    n += count(gene, k, cv);
  }
  return n;
};

size_t CVModel::count(const Gene &gene, size_t k, CVmap &cv) {
  // get the first k string
  Kstr ks(gene.substr(0, k));
  CVmap::iterator iter = cv.find(ks);
  if (iter == cv.end()) {
    cv[ks] = 1.0;
  } else {
    ++(iter->second);
  }

  // get the next kstring
  for (int i = k; i < gene.size(); ++i) {
    ks.behead();
    ks.append(gene[i]);
    CVmap::iterator iter = cv.find(ks);
    if (iter == cv.end()) {
      cv[ks] = 1.0;
    } else {
      ++(iter->second);
    }
  }

  return gene.size() - k + 1;
};

// The Markov Method
void Counting::cv(const Genome &genome, vector<pair<int, CVmap>> &vcv) {
  for (auto &item : vcv) {
    count(genome, item.first, item.second);
  }
};

void Counting::cv(const Gene &gene, vector<pair<int, CVmap>> &vcv) {
  for (auto &item : vcv) {
    count(gene, item.first, item.second);
  }
};

// Hao method based the Markov Model
void HaoMethod::cv(const Genome &genome, vector<pair<int, CVmap>> &vcv) {
  docv(genome, vcv);
}

void HaoMethod::cv(const Gene &gene, vector<pair<int, CVmap>> &vcv) {
  docv(gene, vcv);
}

template <typename T>
void HaoMethod::docv(const T &seq, vector<pair<int, CVmap>> &vcv) {

  // require k to count
  set<int> slist;
  for (auto &item : vcv) {
    slist.insert(item.first);
    slist.insert(item.first - 1);
    slist.insert(item.first - 2);
  }

  // count k string
  map<int, CVmap> mvc;
  map<int, double> nstr;
  for (auto &k : slist) {
    CVmap cv;
    nstr[k] = count(seq, k, cv);
    mvc[k] = cv;
  }

  // get the cv with subtract
  for (auto &item : vcv) {
    int k = item.first;
    double factor = nstr[k] * nstr[k - 2] / (nstr[k - 1] * nstr[k - 1]);
    markov(mvc[k], mvc[k - 1], mvc[k - 2], factor, item.second);
  }
};

void HaoMethod::markov(const CVmap &mck, const CVmap &mckM1, const CVmap &mckM2,
                       double factor, CVmap &cv) {

  CVmap::const_iterator iter;
  for (const auto &cd : mckM2) {
    Kstr ksM2 = cd.first;
    double nksM2 = cd.second;
    for (auto &c : Letter::nonVoid) {
      Kstr ksM1A = ksM2;
      ksM1A.append(c);
      iter = mckM1.find(ksM1A);
      if (iter != mckM1.end()) {
        double nksM1A = iter->second;

        for (auto &d : Letter::nonVoid) {
          Kstr ksM1B = ksM2;
          ksM1B.addhead(d);
          iter = mckM1.find(ksM1B);
          if (iter != mckM1.end()) {
            double nksM1B = iter->second;
            double nks0 = factor * nksM1B * nksM1A / nksM2;

            Kstr ks = ksM1B;
            ks.append(c);
            iter = mck.find(ks);
            double nks = 0;
            if (iter != mck.end())
              nks = iter->second;
            cv[ks] = (nks - nks0) / nks0;
          }
        }
      }
    }
  }
};