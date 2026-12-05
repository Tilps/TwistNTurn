using System;
using System.Collections.Generic;
using System.Text.Json;
using TwistNTurn;
using TwistNTurn.Web.Services;

namespace TwistNTurn.Tests;

[TestClass]
public sealed class BoardHitTesterTests
{
    private const float S = 50.0f;

    private static (float[] x1, float[] y1, float[] x2, float[] y2, float[] len, float[] cx, float[] cy) BuildGeom(Mesh mesh)
    {
        int eCount = mesh.Edges.Count;
        int cCount = mesh.Cells.Count;
        var x1 = new float[eCount];
        var y1 = new float[eCount];
        var x2 = new float[eCount];
        var y2 = new float[eCount];
        var len = new float[eCount];
        for (int e = 0; e < eCount; e++)
        {
            mesh.GetEdgeExtent(mesh.Edges[e], out float rx1, out float ry1, out float rx2, out float ry2);
            x1[e] = rx1 * S;
            y1[e] = ry1 * S;
            x2[e] = rx2 * S;
            y2[e] = ry2 * S;
            len[e] = MathF.Sqrt((x2[e] - x1[e]) * (x2[e] - x1[e]) + (y2[e] - y1[e]) * (y2[e] - y1[e]));
        }

        var cx = new float[cCount];
        var cy = new float[cCount];
        for (int c = 0; c < cCount; c++)
        {
            float sx = 0f, sy = 0f;
            var verts = mesh.Cells[c].Intersections;
            for (int i = 0; i < verts.Count; i++)
            {
                sx += mesh.Intersections[verts[i]].X * S;
                sy += mesh.Intersections[verts[i]].Y * S;
            }
            cx[c] = verts.Count > 0 ? sx / verts.Count : 0f;
            cy[c] = verts.Count > 0 ? sy / verts.Count : 0f;
        }

        return (x1, y1, x2, y2, len, cx, cy);
    }

    private static (int[] start, int[] count, float[] px, float[] py, float[] minX, float[] maxX, float[] minY, float[] maxY, float[] inradius) BuildCellGeom(Mesh mesh)
    {
        var (x1, y1, x2, y2, _, _, _) = BuildGeom(mesh);
        int cCount = mesh.Cells.Count;
        int totalCorners = 0;
        for (int c = 0; c < cCount; c++)
            totalCorners += mesh.Cells[c].Intersections.Count;

        var start = new int[cCount];
        var count = new int[cCount];
        var px = new float[totalCorners];
        var py = new float[totalCorners];
        var minX = new float[cCount];
        var maxX = new float[cCount];
        var minY = new float[cCount];
        var maxY = new float[cCount];
        var inradius = new float[cCount];

        int cursor = 0;
        for (int c = 0; c < cCount; c++)
        {
            var cell = mesh.Cells[c];
            int n = cell.Intersections.Count;
            start[c] = cursor;
            count[c] = n;
            float sx = 0f, sy = 0f;
            float cMinX = float.MaxValue, cMinY = float.MaxValue;
            float cMaxX = float.MinValue, cMaxY = float.MinValue;
            for (int i = 0; i < n; i++)
            {
                float vx = mesh.Intersections[cell.Intersections[i]].X * S;
                float vy = mesh.Intersections[cell.Intersections[i]].Y * S;
                px[cursor] = vx;
                py[cursor] = vy;
                cursor++;
                sx += vx;
                sy += vy;
                if (vx < cMinX) cMinX = vx;
                if (vy < cMinY) cMinY = vy;
                if (vx > cMaxX) cMaxX = vx;
                if (vy > cMaxY) cMaxY = vy;
            }
            minX[c] = cMinX;
            maxX[c] = cMaxX;
            minY[c] = cMinY;
            maxY[c] = cMaxY;

            float mx = n > 0 ? sx / n : 0f;
            float my = n > 0 ? sy / n : 0f;
            float minEdgeDistSq = float.MaxValue;
            foreach (int e in cell.Edges)
            {
                float dSq = BoardHitTester.DistanceToSegmentSq(mx, my, x1[e], y1[e], x2[e], y2[e]);
                if (dSq < minEdgeDistSq) minEdgeDistSq = dSq;
            }
            inradius[c] = minEdgeDistSq < float.MaxValue ? MathF.Sqrt(minEdgeDistSq) : 16f;
        }

        return (start, count, px, py, minX, maxX, minY, maxY, inradius);
    }

    [TestMethod]
    public void ComputeEffectiveDeadZones_ScaleWithDisplayZoomAndCapByEdgeLength()
    {
        float vertDesktop = BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 1.67f, isTouch: false, closestEdgeLengthSvg: 25f);
        Assert.AreEqual(BoardHitTester.DefaultMouseMinSepCssPx / 1.67f, vertDesktop, 0.01f);

        float sepDesktop = BoardHitTester.ComputeEffectiveMinSepSvg(pxPerSvg: 1.67f, isTouch: false, closestEdgeLengthSvg: 25f);
        Assert.AreEqual((BoardHitTester.DefaultMouseMinSepCssPx * BoardHitTester.BisectorDeadZoneRatio) / 1.67f, sepDesktop, 0.01f);

        float vertZoomed = BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 3.34f, isTouch: false, closestEdgeLengthSvg: 25f);
        float sepZoomed = BoardHitTester.ComputeEffectiveMinSepSvg(pxPerSvg: 3.34f, isTouch: false, closestEdgeLengthSvg: 25f);
        Assert.AreEqual(vertDesktop * 0.5f, vertZoomed, 0.01f);
        Assert.AreEqual(sepDesktop * 0.5f, sepZoomed, 0.01f);

        float vertTouch = BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: true, closestEdgeLengthSvg: 50f);
        float vertMouse = BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: false, closestEdgeLengthSvg: 50f);
        Assert.AreEqual(BoardHitTester.DefaultTouchMinSepCssPx / 2.0f, vertTouch, 0.01f);
        Assert.IsGreaterThan(vertMouse, vertTouch);

        float vertCapped = BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 0.4f, isTouch: true, closestEdgeLengthSvg: 25f);
        float sepCapped = BoardHitTester.ComputeEffectiveMinSepSvg(pxPerSvg: 0.4f, isTouch: true, closestEdgeLengthSvg: 25f);
        Assert.AreEqual(25f * BoardHitTester.MaxVertexDeadZoneEdgeFraction, vertCapped, 0.01f);
        Assert.AreEqual(25f * BoardHitTester.MaxEdgeLengthDeadZoneFraction, sepCapped, 0.01f);

        Assert.AreEqual(0f, BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 1.67f, isTouch: false, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: 0f));
        Assert.AreEqual(0f, BoardHitTester.ComputeEffectiveMinSepSvg(pxPerSvg: 1.67f, isTouch: true, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: 0f));
        Assert.AreEqual(15f / 2.0f, BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: false, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: 15f), 0.01f);
        Assert.AreEqual(30f / 2.0f, BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: false, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: 30f), 0.01f);
        Assert.AreEqual(30f / 2.0f, BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: false, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: 50f), 0.01f);
        Assert.AreEqual(BoardHitTester.DefaultMouseMinSepCssPx / 2.0f, BoardHitTester.ComputeEffectiveVertexDeadZoneSvg(pxPerSvg: 2.0f, isTouch: false, closestEdgeLengthSvg: 50f, customMouseMinSepCssPx: float.NaN), 0.01f);
    }

    [TestMethod]
    public void FindClosest_GuardsVerticesAndEdgeDragIgnoresCellCenters()
    {
        Mesh mesh = new Mesh(4, 4, MeshType.Square);
        var (x1, y1, x2, y2, len, cx, cy) = BuildGeom(mesh);

        // Point very close to vertex (0,0) on edge 0 must be blocked when applyMinSep is true
        float ux = (x2[0] - x1[0]) / len[0];
        float uy = (y2[0] - y1[0]) / len[0];
        BoardHitTester.FindClosest(
            x1[0] + ux * 3.0f, y1[0] + uy * 3.0f,
            x1, y1, x2, y2, len, cx, cy,
            includeCells: false, maxAllowedDistSvg: 1.2f * S,
            applyMinSep: true, pxPerSvg: 1.67f, isTouch: false,
            out int nearVertexHit, out _);
        Assert.AreEqual(-1, nearVertexHit);

        // Click near a cell center (closer to cell center [8 SVG] than to top edge [17 SVG])
        float px = cx[0];
        float py = cy[0] - 8.0f;

        BoardHitTester.FindClosest(
            px, py,
            x1, y1, x2, y2, len, cx, cy,
            includeCells: true, maxAllowedDistSvg: 1.2f * S,
            applyMinSep: false, pxPerSvg: 1.5f, isTouch: false,
            out int edgeWithCells, out int cellWithCells);
        Assert.AreEqual(-1, edgeWithCells);
        Assert.AreEqual(0, cellWithCells);

        // During an edge drag (includeCells: false), cell center must NOT block edge selection
        BoardHitTester.FindClosest(
            px, py,
            x1, y1, x2, y2, len, cx, cy,
            includeCells: false, maxAllowedDistSvg: 1.2f * S,
            applyMinSep: true, pxPerSvg: 1.5f, isTouch: false,
            out int edgeDuringDrag, out int cellDuringDrag);
        Assert.AreNotEqual(-1, edgeDuringDrag);
        Assert.AreEqual(-1, cellDuringDrag);
    }

    [TestMethod]
    public void SampleDragSegment_FastDragAcrossMultipleEdges_HitsEveryIntermediateEdge()
    {
        Mesh mesh = new Mesh(6, 6, MeshType.Square);
        var (x1, y1, x2, y2, len, _, _) = BuildGeom(mesh);

        var hitEdges = new HashSet<int>();
        BoardHitTester.SampleDragSegment(
            fromX: 10f, fromY: 0f,
            toX: 190f, toY: 0f,
            x1, y1, x2, y2, len,
            maxAllowedDistSvg: 1.2f * S,
            pxPerSvg: 1.5f,
            isTouch: false,
            e => hitEdges.Add(e));

        Assert.AreEqual(4, hitEdges.Count, $"Expected fast drag across 4 edges to hit all 4 edges, got {hitEdges.Count}.");
    }

    [TestMethod]
    public void SampleCellDragSegment_FastDragAcrossMultipleCells_HitsAllIntermediateCellsAndGuardsCorners()
    {
        Mesh mesh = new Mesh(4, 4, MeshType.Square);
        var cg = BuildCellGeom(mesh);

        // Fast horizontal drag across the top row of 4 cells
        var hitCells = new HashSet<int>();
        BoardHitTester.SampleCellDragSegment(
            fromX: 25f, fromY: 25f,
            toX: 175f, toY: 25f,
            cg.start, cg.count, cg.px, cg.py,
            cg.minX, cg.maxX, cg.minY, cg.maxY, cg.inradius,
            pxPerSvg: 1.67f, isTouch: false,
            c => hitCells.Add(c));

        Assert.AreEqual(4, hitCells.Count, $"Expected fast drag across 4 cells to hit all 4, got {hitCells.Count}.");

        // Outside the board must return -1
        int outsideHit = BoardHitTester.FindCellForDrag(
            -10f, 25f,
            cg.start, cg.count, cg.px, cg.py,
            cg.minX, cg.maxX, cg.minY, cg.maxY, cg.inradius,
            pxPerSvg: 1.67f, isTouch: false);
        Assert.AreEqual(-1, outsideHit);

        // Diagonal drag grazing right near vertex (50,50) must hit ONLY the 2 diagonal cells
        var diagHits = new HashSet<int>();
        BoardHitTester.SampleCellDragSegment(
            fromX: 25f, fromY: 25f,
            toX: 75f, toY: 75f,
            cg.start, cg.count, cg.px, cg.py,
            cg.minX, cg.maxX, cg.minY, cg.maxY, cg.inradius,
            pxPerSvg: 1.67f, isTouch: false,
            c => diagHits.Add(c));
        Assert.AreEqual(2, diagHits.Count, $"Diagonal cell drag should hit only the 2 diagonal cells, got {diagHits.Count}.");

        // Non-square topologies (Hexagonal3, Hexagonal4) hit every cell at its centroid
        foreach (MeshType hexType in new[] { MeshType.Hexagonal2, MeshType.Hexagonal3, MeshType.Hexagonal4 })
        {
            Mesh hexMesh = new Mesh(3, 3, hexType);
            var hcg = BuildCellGeom(hexMesh);
            var (_, _, _, _, _, hcx, hcy) = BuildGeom(hexMesh);
            for (int c = 0; c < hexMesh.Cells.Count; c++)
            {
                int hit = BoardHitTester.FindCellForDrag(
                    hcx[c], hcy[c],
                    hcg.start, hcg.count, hcg.px, hcg.py,
                    hcg.minX, hcg.maxX, hcg.minY, hcg.maxY, hcg.inradius,
                    pxPerSvg: 1.67f, isTouch: false);
                Assert.AreEqual(c, hit, $"Expected {hexType} cell {c} centroid to hit cell {c}.");
            }
        }
    }

    [TestMethod]
    public void UserPreferences_DragDeadZonePx_DefaultsAndRoundTrips()
    {
        var legacy = JsonSerializer.Deserialize("{}", TwistJsonContext.Default.UserPreferences);
        Assert.IsNotNull(legacy);
        Assert.AreEqual(BoardHitTester.DefaultMouseMinSepCssPx, legacy.DragDeadZonePx, 0.001);

        using var game = new GameService();
        game.DragDeadZonePx = 14.0;
        string json = JsonSerializer.Serialize(game.ExportPreferences(), TwistJsonContext.Default.UserPreferences);
        var loaded = JsonSerializer.Deserialize(json, TwistJsonContext.Default.UserPreferences);
        Assert.IsNotNull(loaded);
        Assert.AreEqual(14.0, loaded.DragDeadZonePx, 0.001);

        game.ResetPreferencesToDefaults();
        Assert.AreEqual(BoardHitTester.DefaultMouseMinSepCssPx, game.DragDeadZonePx, 0.001);
    }

    [TestMethod]
    public void SetCellColorDirect_PaintsSkipsNoOpsAndSupportsUndoRedo()
    {
        using var game = new GameService();
        var mesh = new Mesh(3, 3, MeshType.Square);
        mesh.Intersections[0].Type = IntersType.Turn;
        Assert.IsTrue(game.LoadPuzzleText(PuzzleCodec.Encode(mesh, 3, 3)));
        game.ShowCellColors = true;

        Assert.IsTrue(game.ToggleCellColor(0, isAlternative: false));
        Assert.AreEqual(1, game.CurrentMesh!.Cells[0].Color);

        Assert.IsTrue(game.SetCellColorDirect(1, 1));
        Assert.IsTrue(game.SetCellColorDirect(2, 1));
        Assert.AreEqual(1, game.CurrentMesh.Cells[1].Color);
        Assert.AreEqual(1, game.CurrentMesh.Cells[2].Color);

        // Re-applying same target color must be a no-op (no duplicate undo entry)
        Assert.IsFalse(game.SetCellColorDirect(1, 1));
        game.Undo();
        Assert.AreEqual(0, game.CurrentMesh.Cells[2].Color, "Undo should immediately revert cell 2, not a no-op.");
        Assert.AreEqual(1, game.CurrentMesh.Cells[1].Color);

        game.Redo();
        Assert.AreEqual(1, game.CurrentMesh.Cells[2].Color);

        Assert.IsTrue(game.SetCellColorDirect(1, -1));
        Assert.AreEqual(-1, game.CurrentMesh.Cells[1].Color);
        Assert.IsTrue(game.SetCellColorDirect(1, 0));
        Assert.AreEqual(0, game.CurrentMesh.Cells[1].Color);
        game.Undo();
        Assert.AreEqual(-1, game.CurrentMesh.Cells[1].Color);
    }

    [TestMethod]
    public void FixAndUnfix_AreUndoableAndRedoable_AndRevertUnwindsToStartWhenUnfixed()
    {
        using var game = new GameService();
        var mesh = new Mesh(3, 3, MeshType.Square);
        mesh.Intersections[0].Type = IntersType.Turn;
        Assert.IsTrue(game.LoadPuzzleText(PuzzleCodec.Encode(mesh, 3, 3)));

        // Draw edge 0, then Fix
        Assert.IsTrue(game.SetEdgeDirect(0, EdgeState.Filled));
        game.Fix();
        Assert.Contains(0, game.MarkedEdges);
        Assert.AreEqual(EdgeState.Filled, game.CurrentMesh!.Edges[0].State);
        Assert.IsFalse(game.UndoTree.CanRevertToMarkOrRoot, "Already at mark, Revert should be disabled.");

        // Draw edge 1 after Fix -> Revert unwinds to mark (edge 1 empty, edge 0 stays Filled and Marked)
        Assert.IsTrue(game.SetEdgeDirect(1, EdgeState.Filled));
        Assert.IsTrue(game.UndoTree.CanRevertToMarkOrRoot);
        game.RevertToFix();
        Assert.AreEqual(EdgeState.Empty, game.CurrentMesh.Edges[1].State);
        Assert.AreEqual(EdgeState.Filled, game.CurrentMesh.Edges[0].State);
        Assert.Contains(0, game.MarkedEdges);

        // Undo undoes the Fix itself (edge 0 stays Filled and becomes clickable again)
        game.Undo();
        Assert.DoesNotContain(0, game.MarkedEdges);
        Assert.AreEqual(EdgeState.Filled, game.CurrentMesh.Edges[0].State);
        Assert.IsFalse(game.UndoTree.HasMark);

        // Redo restores the Fix
        game.Redo();
        Assert.Contains(0, game.MarkedEdges);
        Assert.IsTrue(game.UndoTree.HasMark);

        // Unfix is also undoable
        game.Unfix();
        Assert.IsEmpty(game.MarkedEdges);
        Assert.IsFalse(game.UndoTree.HasMark);
        Assert.IsTrue(game.UndoTree.CanRevertToMarkOrRoot, "Unfixed with moves on board should allow Revert to start.");

        // Undo restores the prior Fix
        game.Undo();
        Assert.Contains(0, game.MarkedEdges);
        Assert.IsTrue(game.UndoTree.HasMark);

        // Redo Unfix, then draw edge 2, then Revert -> unwinds all the way to start (root)!
        game.Redo();
        Assert.IsTrue(game.SetEdgeDirect(2, EdgeState.Filled));
        game.RevertToFix();
        Assert.AreEqual(EdgeState.Empty, game.CurrentMesh.Edges[0].State);
        Assert.AreEqual(EdgeState.Empty, game.CurrentMesh.Edges[2].State);
        Assert.IsEmpty(game.MarkedEdges);
        Assert.IsFalse(game.UndoTree.CanUndo);
    }
}
