/*
 * Copyright (c) 2022  Wenzhou Institute, University of Chinese Academy of
 * Sciences. See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact Dr.
 * Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-03-16 12:10:27
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-03 Wednesday 15:19:06
 */

#include "cvopts.h"

void CVOpts::init(RealType rt) {
  // set letter type for sequence
  Letter::init(gtype, cgfile);
  // Setup CV model
  CVModel::init(cvmStr);
  // Setup distance/similarity model
  if (rt == RealType::FLOAT)
    CVArray::dsm = Similarity<float>::init(dsmStr);
  else if (rt == RealType::DOUBLE)
    CVvec::dsm = Similarity<double>::init(dsmStr);
  // set CV directory
  setCVname();
};

void CVOpts::setCVdir(const string &dir) {
  cvdir = dir;
  setCVname();
}

void CVOpts::setCVname() {
  if (cvdir.empty()) {
    getCVname = [this](const string &str, int k) {
      return str + "." + cvmStr + to_string(k) + ".gz";
    };
  } else {
    addsuffix(cvdir, '/');
    mkpath(cvdir);
    getCVname = [this](const string &str, int k) {
      return cvdir + getFileName(str) + "." + cvmStr + to_string(k) + ".gz";
    };
  }
}

/*************************************************************
 * for CVArray
 *************************************************************/
size_t CVOpts::calcCVA(const string &fname) const {
  string cvfile = getCVname(fname, kval);
  if (gzvalid(cvfile)) {
    CVAinfo cvhd;
    cvhd.read(cvfile);
    return cvhd.nCV;
  } else {
    CVArray cva;
    cva.calc(fname, kval);
    cva.write(cvfile);
    return cva.cvSize();
  }
};

void CVOpts::getCVA(const string &fname, CVArray &cva) const {
  string cvfile = getCVname(fname, kval);
  if (gzvalid(cvfile)) {
    cva.read(cvfile);
  } else {
    cva.calc(fname, kval);
    if (save)
      cva.write(cvfile);
  }
};
/*************************************************************
 * For CVBundle
 *************************************************************/
void CVOpts::getCVB(const string &fname, CVBundle &cvb) const {
  string cvfile = getCVname(fname, kval);
  if (gzvalid(cvfile)) {
    readCVBundle(cvfile, cvb);
  } else {
    // read genomes
    Genome genome;
    readFasta(fname, genome);
    // get the cv in map format
    cvb.reserve(genome.size());
    vector<pair<int, CVmap>> mcv{make_pair(kval, CVmap())};
    for (auto &gene : genome) {
      CVModel::ptr->cv(gene, mcv);
      cvb.emplace_back(CVvec(mcv.front().second));
      mcv.front().second.clear();
    }
    // save the gene cv for genome into cvbundle
    if (save)
      writeCVBundle(cvfile, cvb);
  }
};
/*************************************************************
 * for CVvec
 *************************************************************/
void CVOpts::getCV(const string &fname, int &k, CVvec &cv) const {
  string cvfile = getCVname(fname, k);
  if (gzvalid(cvfile)) {
    cv.read(cvfile);
  } else {
    cv.calc(fname, k);
    if (save)
      cv.write(cvfile);
  }
};

void CVOpts::calcCV(const string &gfile, const vector<size_t> &klist,
                    bool chk) const {
  vector<pair<int, CVmap>> mcv;
  // check the existed cvfile
  if (chk) {
    for (auto k : klist) {
      string cvfile = getCVname(gfile, k);
      if (!gzvalid(cvfile)) {
        CVmap cv;
        mcv.emplace_back(make_pair(k, cv));
      }
    }
  } else {
    for (auto k : klist) {
      CVmap cv;
      mcv.emplace_back(make_pair(k, cv));
    }
  }

  // calculate the CV
  if (!mcv.empty()) {
    // read genomes
    Genome genome;
    readFasta(gfile, genome);

    // get the cv of all K of the genome
    CVModel::ptr->cv(genome, mcv);

    // write down CVs
    for (auto item : mcv) {
      string outfile = getCVname(gfile, item.first);
      CVvec tmp(item.second);
      tmp.write(outfile);
    }
  }
};
/*************************************************************/
// for triangle file list
void CVOpts::genTriFNList(const vector<string> &gflist,
                          const vector<pair<size_t, size_t>> &pairs,
                          vector<TriFileName> &tflist) const {
  // get cvlist
  vector<string> cvlist(gflist.size());
  for (auto i = 0; i < gflist.size(); i++) {
    cvlist[i] = delsuffix(getCVname(gflist[i], kval), ".gz");
  }
  for (const auto &pr : pairs) {
    tflist.emplace_back(cvlist[pr.first], cvlist[pr.second],
                        _smFN(gflist[pr.first], gflist[pr.second]));
  }
};

string CVOpts::_smFN(const string &astr, const string &bstr) const {
  return mtxdir + getFileName(astr) + "-" + getFileName(bstr) + mtxsuf();
};

/*************************************************************
 * info
 *************************************************************/
string CVOpts::info() const {
  string str;
  str += "Method for Composition Vector: " + cvmStr +
         ", with Kmer = " + to_string(kval);
  str += "\nMethod for Similarity between CV: " + dsmStr;
  str += epsilon < 0 ? ", save Full Matrix"
                     : ", save Similarity >= " + to_string(epsilon);
  return str;
}

string CVOpts::outfn() const {
  return gtype + "." + cvmStr + to_string(kval) + "." + dsmStr;
}

string CVOpts::mtxsuf() const {
  return "." + cvmStr + to_string(kval) + "." + dsmStr;
}

string CVOpts::cvsuf() const { return "." + cvmStr + to_string(kval); }

void CVOpts::checkK(const vector<size_t> &klist) const {
  if (klist.front() < CVModel::ptr->kmin || klist.back() > CVModel::ptr->kmax)
    throw invalid_argument("The range of k value is [" +
                           to_string(CVModel::ptr->kmin) + "," +
                           to_string(CVModel::ptr->kmax) + "]");
}
