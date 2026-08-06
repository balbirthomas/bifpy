Preface
=======

This manual is written and maintained by the bifpy developers.

Large parts of it - most of :doc:`guide/index` in particular - are
adapted from Auto-07p's own manual, *AUTO-07p: Continuation and
Bifurcation Software for Ordinary Differential Equations*
[DoedelOldeman2021]_, by Eusebius J. Doedel and Bart E. Oldeman, with
major contributions from Alan R. Champneys, Fabio Dercole, Thomas
Fairgrieve, Yuri Kuznetsov, Randy Paffenroth, Bjorn Sandstede, Xianjun
Wang, and Chenghai Zhang. Auto-07p's own algorithms, AUTO-constants,
and file formats - the subject of most of this manual - are their
work, not bifpy's own; bifpy is an independent Python interface to
Auto-07p's own compiled engine, and this manual adapts their own
manual's own explanations to bifpy's own Python API throughout, rather
than reproducing their text verbatim.

Auto-07p is distributed under the terms of the BSD license:

    Copyright © 1979-2007, E. J. Doedel, California Institute of
    Technology, and Concordia University. All rights reserved.

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions
    are met:

    - Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    - Redistributions in binary form must reproduce the above
      copyright notice, this list of conditions and the following
      disclaimer listed in this license in the documentation and/or
      other materials provided with the distribution.

    - Neither the name of the copyright holders nor the names of its
      contributors may be used to endorse or promote products derived
      from this software without specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
    "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
    LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
    FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
    COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
    INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
    (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
    SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
    HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT,
    STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED
    OF THE POSSIBILITY OF SUCH DAMAGE.

This applies to Auto-07p's own manual text, not only its compiled
engine (confirmed from the installed ``auto-07p`` Debian package's own
``debian/copyright``, which places ``doc/auto.tex`` under the same
blanket BSD-3-Clause grant as the rest of Auto-07p, with no more
specific override for it) - permitting this manual's own adaptation of
it.
