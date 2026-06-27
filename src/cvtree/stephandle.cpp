/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 10:23:37
 */

#include "stephandle.h"
/// set max memory
void StepHandle::setMaxMem(float ms, size_t ng, size_t nk) {
  float maxNameLen = 2048.0;
  float giga = 1073741824.0;
  float bs =
      maxNameLen * ng + float(nk) * ng * (ng - 1) * sizeof(double) / 2 + giga;
  maxM = ms - bs;
};

/// for StepHandle
void StepHandle::setflist(const vector<string> &flist) {
  cvlist.clear();
  restlist.clear();
  cvlist.reserve(flist.size());
  restlist.reserve(flist.size());
  for (size_t i = 0; i < flist.size(); ++i) {
    cvlist.emplace_back(CVitem(i, flist[i]));
    restlist.emplace_back(&cvlist[i]);
  }
};

float StepHandle::setStep(const Mdist &dm) { 
  // sort restlist by number of NAN
  sort(restlist.begin(), restlist.end(),
       [](auto &a, auto &b) { return a->nNAN < b->nNAN; });

  // chop the large NAN number item to step list
  float size(0.0);
  steplist.clear();
  for (auto iter = restlist.rbegin(); iter != restlist.rend(); ++iter) {
    if (size < maxM) {
      steplist.emplace_back(*iter);
      size += cvsize((*iter)->fname);
    } else {
      break;
    }
  }
  size_t nrest = restlist.size() - steplist.size();
  restlist.resize(nrest);

#ifdef _OPENMP
  if (restlist.size() < omp_get_max_threads()) {
    steplist.insert(steplist.end(), restlist.begin(), restlist.end());
    vector<CVitem *>().swap(restlist);
  }
#endif

  return size;
}

void StepHandle::updateStep(const Mdist &dm) {
  // clean cv in the steplist
  for (auto &item : steplist) {
    item->clear();
  }

  // get the nonNAN cvitems in restlist
  for (auto i = 1; i < restlist.size(); ++i) {
    for (auto j = 0; j < i; ++j) {
      if (dm.isNAN(restlist[i]->ndx, restlist[j]->ndx)) {
        ++restlist[i]->nNAN;
        ++restlist[j]->nNAN;
      }
    }
  }

  // get the nonNAN list to restlist
  vector<CVitem *> nanlist;
  for (auto &ci : restlist)
    if (ci->nNAN > 0)
      nanlist.emplace_back(ci);
  restlist.swap(nanlist);
}

size_t StepHandle::length() const { return steplist.size(); };

void StepHandle::fillBlock() {
#pragma omp parallel for
  for (auto i = 0; i < steplist.size(); ++i) {
    steplist[i]->fill();
  }
  return;
};

void StepHandle::setdist4NAN(Mdist &dm, const CVitem &it1, const CVitem &it2) {
  if (dm.isNAN(it1.ndx, it2.ndx)) {
    dm.setdist(it1.ndx, it2.ndx, it1.cv.calcDist(it2.cv));
  }
};

void StepHandle::calcInDist(Mdist &dm) {
  // for the intro-distances between the genomes
  OMP4TriAngleLoop loopOpt(steplist.size());
#pragma omp parallel for
  for (auto i = loopOpt.outBeg; i < loopOpt.outEnd; ++i) {
    for (auto j = loopOpt.inBeg; j < i; ++j) {
      setdist4NAN(dm, *steplist[i], *steplist[j]);
    }

    auto ir = loopOpt.inEnd - i;
    for (auto j = loopOpt.inBeg; j < ir; ++j) {
      setdist4NAN(dm, *steplist[ir], *steplist[j]);
    }
  }

  return;
};

void StepHandle::calcOutDist(Mdist &dm) {
// for the intro-distances between the genomes
#pragma omp parallel for
  for (auto i = 0; i < restlist.size(); ++i) {
    // read an orginal cv
    restlist[i]->fill();

    // obtain the distances between the genome and the extend genomes
    for (auto j = 0; j < steplist.size(); ++j) {
      setdist4NAN(dm, *restlist[i], *steplist[j]);
    }
    restlist[i]->clear();
  }
  return;
};

void StepHandle::execute(const vector<string> &flist, Mdist &dm) {

  setflist(flist);
  updateStep(dm);
  long ndx(0);

  while (!restlist.empty()) {
    // check the memory and set steps
    theInfo(infoStep(++ndx, setStep(dm)), 1);

    // read the extend cv of the step
    fillBlock();
    theInfo("Complete read CVs", 1);

    // calculate the inner distances
    calcInDist(dm);
    theInfo("Complete calculate of main block");

    // calculate the outer distances
    if (!restlist.empty()) {
      calcOutDist(dm);
      theInfo("Complete calculate of rest block", -1);
    } else {
      theInfo("No rest block calculate are required", -1);
    }
    // clean the cvs
    updateStep(dm);

    // output complete infomation
    theInfo("Complete Distance Calculate of the Block", -1);
  }
}

string StepHandle::infoStep(long ndx, float size) {
  string str = "Start the calculate step " + to_string(ndx);
  str += "\n" + to_string(steplist.size()) + "/" +
         to_string(steplist.size() + restlist.size()) +
         " CVs will be resident in memory,\nwhich size is " +
         to_string(size / 1073741824) + "G";
  return str;
}