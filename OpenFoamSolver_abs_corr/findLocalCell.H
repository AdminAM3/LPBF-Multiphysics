#ifndef findLocalCell_H
#define findLocalCell_H


namespace Foam
{

    /**
     * Find the cell containing the given point p within the mesh.
     *
     * The search starts from the provided seed cell and expands locally using
     * the cell-to-cell connectivity. If the local search exceeds maxLocalSearch
     * iterations, or if the point is determined to be too close to the mesh
     * boundaries (i.e. within TopMeshYDim of any boundary in x, y, or z), then
     * the function returns -1 (indicating that the ray is out-of-bound) or
     * falls back to a global search.
     *
     * @param p             The point for which the cell is to be found.
     * @param seedCellID    The starting cell index for the local search.
     * @param mesh          The polyMesh in which to search.
     * @return              The cell index containing p, or -1 if p is too near a boundary or not found locally.
     */
    label findLocalCell
    (
        const point& p,
        const label seedCellID,
        const polyMesh& mesh,
        const scalar TopMeshYDim,
        const vector xyzMin,
        const vector xyzMax
    )
    {
        // --- 1. 检查点是否接近网格边界 ---

        // 如果点 p 与包围盒中任一边界的距离小于 TopMeshYDim，则认为该点出界，
        // 返回 -1 作为 cellID。
        if ((p.x() - xyzMin[0] < TopMeshYDim) ||
            (xyzMax[0] - p.x() < TopMeshYDim) ||
            (p.y() - xyzMin[1] < TopMeshYDim) ||
            (xyzMax[1] - p.y() < TopMeshYDim) ||
            (p.z() - xyzMin[2] < TopMeshYDim) ||
            (xyzMax[2] - p.z() < TopMeshYDim))
        {
            return -1;
        }

        // --- 2. 如果种子 cell 无效，则直接使用全局搜索 ---
        if (seedCellID < 0 || seedCellID >= mesh.nCells())
        {
            return mesh.findCell(p);
        }

        // --- 3. 检查点 p 是否位于种子 cell 内 ---
        if (mesh.pointInCell(p, seedCellID))
        {
            return seedCellID;
        }

        // --- 4. 准备局部搜索 ---
        // 获取 cell 之间的连接信息（cellCells）
        const labelListList& cellCells = mesh.cellCells();

        // 创建一个列表用于存放待检查的 cell 索引，采用先进先出（FIFO）策略。
        SLList<label> toCheck;
        const labelList& seedCellCells = cellCells[seedCellID];
        forAll(seedCellCells, ccI)
        {
            toCheck.append(seedCellCells[ccI]);
        }

        // 创建一个哈希集合，存储已检查过的 cell，以避免重复搜索。
        labelHashSet checked;

        // 用于限制局部搜索的迭代次数。
        label searchCount = 0;

        // --- 5. 进行局部（广度优先）搜索 ---
        while (toCheck.size() > 0)
        {
            // 取出列表头部的 cell 索引
            const label cellID = toCheck.removeHead();

            // 判断点 p 是否位于该 cell 内
            if (mesh.pointInCell(p, cellID))
            {
                return cellID;
            }

            // 标记该 cell 为已检查
            checked.insert(cellID);
            searchCount++;
            
        }

        SLList<label> toCheck2;
        forAll(checked, ccI)
        {
            toCheck2.append(checked[ccI]);
            const label cellID = checked[ccI];
            const labelList& curCellCells = cellCells[cellID];
            forAll(curCellCells, ccJ)
            {
                if (!checked.found(curCellCells[ccJ]))
                {
                    toCheck2.append(curCellCells[ccJ]);
                }
            }
        }

        while (toCheck2.size() > 0)
        {
            // 取出列表头部的 cell 索引
            const label cellID = toCheck2.removeHead();

            // 判断点 p 是否位于该 cell 内
            if (mesh.pointInCell(p, cellID))
            {
                return cellID;
            }
            
            searchCount++;
            
        }
        // --- 6. 如果局部搜索失败，使用全局搜索（N2 搜索） ---
        //Info << "local search failed after " << searchCount << endl;
        //Info << "local search failed at " << p << endl;

        const label cellID_global = mesh.findCell(p);
        if(!(cellID_global<0))
        {
            // Info << "but global search found " << p << endl;
            return cellID_global;
        }
        else
        {
            return -1;
        }
    }

} // End namespace Foam

#endif
