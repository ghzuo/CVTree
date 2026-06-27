/*
 * Copyright (c) 2022
 * Wenzhou Institute, University of Chinese Academy of Sciences.
 * See the accompanying Manual for the contributors and the way to
 * cite this work. Comments and suggestions welcome. Please contact
 * Dr. Guanghong Zuo <ghzuo@ucas.ac.cn>
 *
 * @Author: Dr. Guanghong Zuo
 * @Date: 2022-11-18 10:52:01
 * @Last Modified By: Dr. Guanghong Zuo
 * @Last Modified Time: 2026-06-24 Wednesday 17:43:49
 */

#ifndef MARKTREE_H
#define MARKTREE_H

#include "setsym.h"
#include "tree.h"

struct MarkNode : public Node {
  SetSym content;

  MarkNode() = default;

  static MarkNode *initial();
  Node *reproduct() override;
  Node *reproduct(size_t) override;
  Node *reproduct(size_t, const string &) override;
  Node *reproduct(size_t, const vector<Node *> &) override;

  void setOneContent(const size_t nItems, const size_t iItem);
  void flipContent();
  void _unionChildren();
  void setBranchContents();
  void initContent(map<string, SetSym>&, bool rooted=true);
  bool setAllContents(const map<string, SetSym>&);
  void getBranchContents(set<SetSym>&);
  void chkNotes(const set<SetSym>&);
  void bootTree(const vector<string>&);

};

#endif // !MARKTREE_H