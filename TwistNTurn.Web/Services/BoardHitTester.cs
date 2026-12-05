using System;

namespace TwistNTurn.Web.Services
{
    /// <summary>
    /// Screen-space-aware hit testing and drag-path sampling for interactive SVG puzzle boards.
    /// Converts physical pointer accuracy (in CSS screen pixels) into SVG units using the current
    /// viewport/zoom scale, capped relative to each edge's length so short edges on non-square
    /// topologies remain reliably selectable.
    /// </summary>
    public static class BoardHitTester
    {
        public const float DefaultMouseMinSepCssPx = 10.0f;
        public const float DefaultTouchMinSepCssPx = 12.0f;
        public const float MaxVertexDeadZoneEdgeFraction = 0.32f;
        public const float BisectorDeadZoneRatio = 0.45f;
        public const float MaxEdgeLengthDeadZoneFraction = 0.16f;
        public const float MaxCustomMouseMinSepCssPx = 30.0f;
        public const float DragSampleStepCssPx = 4.0f;
        public const int MaxInterpolatedStepsPerSegment = 40;

        public static float DistanceToSegmentSq(float px, float py, float sx, float sy, float ex, float ey)
        {
            float dx = ex - sx;
            float dy = ey - sy;
            float lenSq = dx * dx + dy * dy;
            if (lenSq == 0f)
            {
                float ddx = px - sx;
                float ddy = py - sy;
                return ddx * ddx + ddy * ddy;
            }
            float t = Math.Clamp(((px - sx) * dx + (py - sy) * dy) / lenSq, 0.0f, 1.0f);
            float nearX = sx + t * dx;
            float nearY = sy + t * dy;
            float distx = nearX - px;
            float disty = nearY - py;
            return distx * distx + disty * disty;
        }

        private static float ResolveTargetDeadZoneCssPx(bool isTouch, float? customMouseMinSepCssPx)
        {
            float baseMousePx = (customMouseMinSepCssPx.HasValue && float.IsFinite(customMouseMinSepCssPx.Value))
                ? Math.Clamp(customMouseMinSepCssPx.Value, 0f, MaxCustomMouseMinSepCssPx)
                : DefaultMouseMinSepCssPx;
            return isTouch
                ? (baseMousePx > 0f ? baseMousePx + (DefaultTouchMinSepCssPx - DefaultMouseMinSepCssPx) : 0f)
                : baseMousePx;
        }

        /// <summary>
        /// Computes the circular vertex-intersection exclusion radius in SVG units from physical
        /// CSS-pixel accuracy, capped at a fraction of the candidate edge's length so short edges
        /// always keep their middle selectable.
        /// </summary>
        public static float ComputeEffectiveVertexDeadZoneSvg(
            float pxPerSvg,
            bool isTouch,
            float closestEdgeLengthSvg,
            float? customMouseMinSepCssPx = null)
        {
            float safeScale = (float.IsFinite(pxPerSvg) && pxPerSvg > 0.05f) ? pxPerSvg : 1.0f;
            float targetCssPx = ResolveTargetDeadZoneCssPx(isTouch, customMouseMinSepCssPx);
            if (targetCssPx <= 0f)
                return 0f;

            float radiusSvg = targetCssPx / safeScale;

            if (closestEdgeLengthSvg > 0f)
            {
                float maxForEdge = closestEdgeLengthSvg * MaxVertexDeadZoneEdgeFraction;
                if (radiusSvg > maxForEdge)
                    radiusSvg = maxForEdge;
            }

            return radiusSvg;
        }

        /// <summary>
        /// Computes the bisector separation tie-breaker (<c>d2 - d1</c>) in SVG units from physical
        /// CSS-pixel accuracy, scaled by <paramref name="pxPerSvg"/> and capped at a fraction of the
        /// candidate edge's length so obtuse-angled cells are not pinched off far away from vertices.
        /// </summary>
        public static float ComputeEffectiveMinSepSvg(
            float pxPerSvg,
            bool isTouch,
            float closestEdgeLengthSvg,
            float? customMouseMinSepCssPx = null)
        {
            float safeScale = (float.IsFinite(pxPerSvg) && pxPerSvg > 0.05f) ? pxPerSvg : 1.0f;
            float targetCssPx = ResolveTargetDeadZoneCssPx(isTouch, customMouseMinSepCssPx) * BisectorDeadZoneRatio;
            if (targetCssPx <= 0f)
                return 0f;

            float minSepSvg = targetCssPx / safeScale;

            if (closestEdgeLengthSvg > 0f)
            {
                float maxForEdge = closestEdgeLengthSvg * MaxEdgeLengthDeadZoneFraction;
                if (minSepSvg > maxForEdge)
                    minSepSvg = maxForEdge;
            }

            return minSepSvg;
        }

        public static void FindClosest(
            float px,
            float py,
            ReadOnlySpan<float> edgeX1,
            ReadOnlySpan<float> edgeY1,
            ReadOnlySpan<float> edgeX2,
            ReadOnlySpan<float> edgeY2,
            ReadOnlySpan<float> edgeLengths,
            ReadOnlySpan<float> cellMidX,
            ReadOnlySpan<float> cellMidY,
            bool includeCells,
            float maxAllowedDistSvg,
            bool applyMinSep,
            float pxPerSvg,
            bool isTouch,
            out int closestEdge,
            out int closestCell,
            float? customMouseMinSepCssPx = null)
        {
            closestEdge = -1;
            closestCell = -1;

            int eCount = edgeX1.Length;
            float distanceSq = float.MaxValue;
            float secondDistanceSq = float.MaxValue;

            for (int i = 0; i < eCount; i++)
            {
                float curDistSq = DistanceToSegmentSq(px, py, edgeX1[i], edgeY1[i], edgeX2[i], edgeY2[i]);
                if (curDistSq <= distanceSq)
                {
                    secondDistanceSq = distanceSq;
                    distanceSq = curDistSq;
                    closestEdge = i;
                }
                else if (curDistSq <= secondDistanceSq)
                {
                    secondDistanceSq = curDistSq;
                }
            }

            if (includeCells)
            {
                int cCount = cellMidX.Length;
                for (int c = 0; c < cCount; c++)
                {
                    float distx = cellMidX[c] - px;
                    float disty = cellMidY[c] - py;
                    float curDistSq = distx * distx + disty * disty;
                    if (curDistSq <= distanceSq)
                    {
                        closestEdge = -1;
                        closestCell = c;
                        secondDistanceSq = distanceSq;
                        distanceSq = curDistSq;
                    }
                    else if (curDistSq <= secondDistanceSq)
                    {
                        secondDistanceSq = curDistSq;
                    }
                }
            }

            float maxAllowedSq = maxAllowedDistSvg * maxAllowedDistSvg;
            if (distanceSq > maxAllowedSq)
            {
                closestEdge = -1;
                closestCell = -1;
                return;
            }

            if (applyMinSep && closestEdge >= 0)
            {
                float edgeLen = closestEdge < edgeLengths.Length ? edgeLengths[closestEdge] : 0f;

                float vertexRadius = ComputeEffectiveVertexDeadZoneSvg(pxPerSvg, isTouch, edgeLen, customMouseMinSepCssPx);
                if (vertexRadius > 0f)
                {
                    float dx1 = px - edgeX1[closestEdge];
                    float dy1 = py - edgeY1[closestEdge];
                    float dx2 = px - edgeX2[closestEdge];
                    float dy2 = py - edgeY2[closestEdge];
                    float minVertDistSq = MathF.Min(dx1 * dx1 + dy1 * dy1, dx2 * dx2 + dy2 * dy2);
                    if (minVertDistSq < vertexRadius * vertexRadius)
                    {
                        closestEdge = -1;
                        closestCell = -1;
                        return;
                    }
                }

                float minSep = ComputeEffectiveMinSepSvg(pxPerSvg, isTouch, edgeLen, customMouseMinSepCssPx);
                if (minSep > 0f && distanceSq + 2f * minSep * MathF.Sqrt(distanceSq) + minSep * minSep > secondDistanceSq)
                {
                    closestEdge = -1;
                    closestCell = -1;
                }
            }
        }

        /// <summary>
        /// Samples along the segment from (<paramref name="fromX"/>, <paramref name="fromY"/>) to
        /// (<paramref name="toX"/>, <paramref name="toY"/>) in screen-pixel-sized increments and invokes
        /// <paramref name="onEdgeHit"/> for each unambiguous edge crossed along the path.
        /// </summary>
        public static void SampleDragSegment(
            float fromX,
            float fromY,
            float toX,
            float toY,
            ReadOnlySpan<float> edgeX1,
            ReadOnlySpan<float> edgeY1,
            ReadOnlySpan<float> edgeX2,
            ReadOnlySpan<float> edgeY2,
            ReadOnlySpan<float> edgeLengths,
            float maxAllowedDistSvg,
            float pxPerSvg,
            bool isTouch,
            Action<int> onEdgeHit,
            float? customMouseMinSepCssPx = null)
        {
            float safeScale = (float.IsFinite(pxPerSvg) && pxPerSvg > 0.05f) ? pxPerSvg : 1.0f;
            float stepSvg = Math.Clamp(DragSampleStepCssPx / safeScale, 1.5f, 6.0f);

            float dx = toX - fromX;
            float dy = toY - fromY;
            float dist = MathF.Sqrt(dx * dx + dy * dy);
            int steps = dist > stepSvg
                ? Math.Min(MaxInterpolatedStepsPerSegment, (int)MathF.Ceiling(dist / stepSvg))
                : 1;

            for (int k = 1; k <= steps; k++)
            {
                float t = (float)k / steps;
                float sx = fromX + dx * t;
                float sy = fromY + dy * t;
                FindClosest(
                    sx,
                    sy,
                    edgeX1,
                    edgeY1,
                    edgeX2,
                    edgeY2,
                    edgeLengths,
                    ReadOnlySpan<float>.Empty,
                    ReadOnlySpan<float>.Empty,
                    includeCells: false,
                    maxAllowedDistSvg: maxAllowedDistSvg,
                    applyMinSep: true,
                    pxPerSvg: safeScale,
                    isTouch: isTouch,
                    out int closestEdge,
                    out _,
                    customMouseMinSepCssPx: customMouseMinSepCssPx);

                if (closestEdge != -1)
                {
                    onEdgeHit(closestEdge);
                }
            }
        }

        public const float CellDragVertexClearanceRatio = 0.65f;
        public const float MaxCellDragVertexInradiusFraction = 0.35f;

        /// <summary>
        /// Standard ray-casting point-in-polygon check for simple cell polygons.
        /// </summary>
        public static bool PointInPolygon(float px, float py, ReadOnlySpan<float> polyX, ReadOnlySpan<float> polyY)
        {
            int count = polyX.Length;
            if (count < 3) return false;

            bool inside = false;
            for (int i = 0, j = count - 1; i < count; j = i++)
            {
                float xi = polyX[i], yi = polyY[i];
                float xj = polyX[j], yj = polyY[j];
                bool crosses = ((yi > py) != (yj > py)) &&
                               (px < (xj - xi) * (py - yi) / (yj - yi) + xi);
                if (crosses)
                    inside = !inside;
            }
            return inside;
        }

        /// <summary>
        /// Finds the cell containing (<paramref name="px"/>, <paramref name="py"/>) during a
        /// cell-shading drag, ignoring points right on a vertex corner so diagonal drags don't
        /// accidentally clip corner-adjacent neighbor cells.
        /// </summary>
        public static int FindCellForDrag(
            float px,
            float py,
            ReadOnlySpan<int> cellPolyStart,
            ReadOnlySpan<int> cellPolyCount,
            ReadOnlySpan<float> cellPolyX,
            ReadOnlySpan<float> cellPolyY,
            ReadOnlySpan<float> cellMinX,
            ReadOnlySpan<float> cellMaxX,
            ReadOnlySpan<float> cellMinY,
            ReadOnlySpan<float> cellMaxY,
            ReadOnlySpan<float> cellInradius,
            float pxPerSvg,
            bool isTouch,
            float? customMouseMinSepCssPx = null)
        {
            int cCount = cellPolyStart.Length;
            float safeScale = (float.IsFinite(pxPerSvg) && pxPerSvg > 0.05f) ? pxPerSvg : 1.0f;
            float baseVertexSvg = ResolveTargetDeadZoneCssPx(isTouch, customMouseMinSepCssPx) * CellDragVertexClearanceRatio / safeScale;

            for (int c = 0; c < cCount; c++)
            {
                if (px < cellMinX[c] || px > cellMaxX[c] || py < cellMinY[c] || py > cellMaxY[c])
                    continue;

                int start = cellPolyStart[c];
                int count = cellPolyCount[c];
                var vx = cellPolyX.Slice(start, count);
                var vy = cellPolyY.Slice(start, count);
                if (!PointInPolygon(px, py, vx, vy))
                    continue;

                float cornerRadius = MathF.Min(baseVertexSvg, cellInradius[c] * MaxCellDragVertexInradiusFraction);
                if (cornerRadius > 0f)
                {
                    float cornerRadiusSq = cornerRadius * cornerRadius;
                    for (int k = 0; k < count; k++)
                    {
                        float ddx = px - vx[k];
                        float ddy = py - vy[k];
                        if (ddx * ddx + ddy * ddy < cornerRadiusSq)
                            return -1;
                    }
                }

                return c;
            }

            return -1;
        }

        /// <summary>
        /// Samples along the segment from (<paramref name="fromX"/>, <paramref name="fromY"/>) to
        /// (<paramref name="toX"/>, <paramref name="toY"/>) in screen-pixel-sized increments and invokes
        /// <paramref name="onCellHit"/> for each cell interior crossed during a cell-shading drag.
        /// </summary>
        public static void SampleCellDragSegment(
            float fromX,
            float fromY,
            float toX,
            float toY,
            ReadOnlySpan<int> cellPolyStart,
            ReadOnlySpan<int> cellPolyCount,
            ReadOnlySpan<float> cellPolyX,
            ReadOnlySpan<float> cellPolyY,
            ReadOnlySpan<float> cellMinX,
            ReadOnlySpan<float> cellMaxX,
            ReadOnlySpan<float> cellMinY,
            ReadOnlySpan<float> cellMaxY,
            ReadOnlySpan<float> cellInradius,
            float pxPerSvg,
            bool isTouch,
            Action<int> onCellHit,
            float? customMouseMinSepCssPx = null)
        {
            float safeScale = (float.IsFinite(pxPerSvg) && pxPerSvg > 0.05f) ? pxPerSvg : 1.0f;
            float stepSvg = Math.Clamp(DragSampleStepCssPx / safeScale, 1.5f, 6.0f);

            float dx = toX - fromX;
            float dy = toY - fromY;
            float dist = MathF.Sqrt(dx * dx + dy * dy);
            int steps = dist > stepSvg
                ? Math.Min(MaxInterpolatedStepsPerSegment, (int)MathF.Ceiling(dist / stepSvg))
                : 1;

            for (int k = 1; k <= steps; k++)
            {
                float t = (float)k / steps;
                float sx = fromX + dx * t;
                float sy = fromY + dy * t;
                int hitCell = FindCellForDrag(
                    sx,
                    sy,
                    cellPolyStart,
                    cellPolyCount,
                    cellPolyX,
                    cellPolyY,
                    cellMinX,
                    cellMaxX,
                    cellMinY,
                    cellMaxY,
                    cellInradius,
                    safeScale,
                    isTouch,
                    customMouseMinSepCssPx);

                if (hitCell != -1)
                {
                    onCellHit(hitCell);
                }
            }
        }
    }
}
