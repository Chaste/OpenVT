Alternative versions of CurvedVertexEdgesModifierSimplified (_ci, _co, _ct). Each defines the
same class name as src/Test02MonolayerGrowth/CurvedVertexEdgesModifierSimplified.cpp, so they
cannot all be inside src/ (Chaste compiles every .cpp under src/, and the duplicate class fails
to link). Moved here unchanged on 2026-12-15. To use one, swap it with the file in src/.
