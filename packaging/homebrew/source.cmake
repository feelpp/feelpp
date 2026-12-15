# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

# CPack matches absolute paths. Start each exclusion inside the exported tree
# so that a parent such as $TMPDIR/build/ cannot exclude the entire package.
list(GET CPACK_INSTALLED_DIRECTORIES 0 root)
string(REGEX REPLACE "([][.+*?()^$|\\\\])" "\\\\\\1" root "${root}")
list(TRANSFORM CPACK_IGNORE_FILES PREPEND "^${root}.*")
