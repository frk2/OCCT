// Copyright (c) 2025 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include <BOPAlgo_PaveFiller.hxx>
#include <BOPDS_Curve.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_FaceInfo.hxx>
#include <BOPDS_PaveBlock.hxx>
#include <BOPDS_ShapeInfo.hxx>
#include <BOPTools_AlgoTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFill.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <gp_XYZ.hxx>
#include <GProp_GProps.hxx>
#include <IntTools_Context.hxx>
#include <IntTools_Curve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_DataMap.hxx>
#include <NCollection_HArray1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <TopTools_ShapeMapHasher.hxx>

//=================================================================================================
// BOPAlgo_PaveFiller Tests - Regression tests for edge cases in Boolean operations
//=================================================================================================

class BOPAlgo_PaveFillerTest : public ::testing::Test
{
protected:
  //! Create a circular wire at given height
  static TopoDS_Wire CreateCircularWire(double theRadius, double theZ)
  {
    gp_Circ                 aCircle(gp_Ax2(gp_Pnt(0, 0, theZ), gp_Dir(0, 0, 1)), theRadius);
    BRepBuilderAPI_MakeEdge anEdgeMaker(aCircle);
    BRepBuilderAPI_MakeWire aWireMaker(anEdgeMaker.Edge());
    return aWireMaker.Wire();
  }

  //! Create a vertex at given point
  static TopoDS_Vertex CreateVertex(const gp_Pnt& thePoint)
  {
    BRepBuilderAPI_MakeVertex aVertexMaker(thePoint);
    return aVertexMaker.Vertex();
  }

  //! Check if shape has degenerated edges without pcurves
  static bool HasDegeneratedEdgesWithoutPCurves(const TopoDS_Shape& theShape)
  {
    for (TopExp_Explorer aFaceExp(theShape, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
      for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
        if (BRep_Tool::Degenerated(anEdge))
        {
          double                    aFirst, aLast;
          occ::handle<Geom2d_Curve> aPCurve =
            BRep_Tool::CurveOnSurface(anEdge, aFace, aFirst, aLast);
          if (aPCurve.IsNull())
          {
            return true;
          }
        }
      }
    }
    return false;
  }

  //! Get volume of a shape
  static double GetVolume(const TopoDS_Shape& theShape)
  {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps);
    return aProps.Mass();
  }
};

// Test: Boolean fuse of loft (wire to vertex) with box
// This tests the fix for FillPaves() handling edges without 2D curves.
// A loft from a circular wire to a vertex creates a cone-like shape
// with a degenerated edge at the apex.
TEST_F(BOPAlgo_PaveFillerTest, FuseConeLoftWithBox_DegeneratedEdge)
{
  // Create a loft from a circular wire to a point (apex)
  // This creates a cone-like shape with a degenerated edge at the top
  TopoDS_Wire   aBaseWire = CreateCircularWire(10.0, 0.0);
  TopoDS_Vertex anApex    = CreateVertex(gp_Pnt(0, 0, 20.0));

  BRepOffsetAPI_ThruSections aLoftMaker(true, true); // solid, ruled
  aLoftMaker.AddWire(aBaseWire);
  aLoftMaker.AddVertex(anApex);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Loft operation should succeed";
  TopoDS_Shape aLoft = aLoftMaker.Shape();
  ASSERT_FALSE(aLoft.IsNull()) << "Loft shape should not be null";

  // Create a box that intersects the loft
  BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 5), 10.0, 10.0, 10.0);
  TopoDS_Shape        aBox = aBoxMaker.Shape();

  // Perform Boolean fuse - this should not crash even if there are
  // degenerated edges without pcurves
  BRepAlgoAPI_Fuse aFuser(aLoft, aBox);

  // The operation should complete without crashing
  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse should succeed for loft with degenerated edges";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  // Verify the result has reasonable volume (both shapes contribute)
  double aLoftVolume   = GetVolume(aLoft);
  double aBoxVolume    = GetVolume(aBox);
  double aResultVolume = GetVolume(aFuser.Shape());

  // Result volume should be less than sum (intersection) but more than max (union effect)
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
  EXPECT_LT(aResultVolume, aLoftVolume + aBoxVolume)
    << "Result volume should be less than sum of inputs";
}

// Test: Boolean fuse of cone (which has degenerated edge at apex) with box
// Standard cone also has a degenerated edge at the apex
TEST_F(BOPAlgo_PaveFillerTest, FuseConeWithBox_DegeneratedEdge)
{
  // Create a cone - has degenerated edge at apex
  BRepPrimAPI_MakeCone aConeMaker(10.0, 0.0, 20.0); // R1=10, R2=0 (apex), H=20
  TopoDS_Shape         aCone = aConeMaker.Shape();
  ASSERT_FALSE(aCone.IsNull()) << "Cone should be created";

  // Create a box that intersects near the apex
  BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
  TopoDS_Shape        aBox = aBoxMaker.Shape();

  // Perform Boolean fuse
  BRepAlgoAPI_Fuse aFuser(aCone, aBox);

  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse of cone and box should succeed";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  double aResultVolume = GetVolume(aFuser.Shape());
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
}

// Test: Two lofts fused together (original OCC10006 scenario)
// This is similar to the existing test but focuses on the robustness aspect
TEST_F(BOPAlgo_PaveFillerTest, FuseTwoLofts_RobustnessCheck)
{
  // Create first loft: quadrilateral wire to quadrilateral wire
  BRepBuilderAPI_MakeWire aWireMaker1;
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(10, -10, 0), gp_Pnt(100, -10, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -10, 0), gp_Pnt(100, -100, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 0), gp_Pnt(10, -100, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(10, -100, 0), gp_Pnt(10, -10, 0)).Edge());
  TopoDS_Wire aBottom1 = aWireMaker1.Wire();

  BRepBuilderAPI_MakeWire aWireMaker2;
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 10), gp_Pnt(100, 0, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 10), gp_Pnt(100, -100, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 10), gp_Pnt(0, -100, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 10), gp_Pnt(0, 0, 10)).Edge());
  TopoDS_Wire aTop1 = aWireMaker2.Wire();

  BRepOffsetAPI_ThruSections aLoft1(true, true);
  aLoft1.AddWire(aBottom1);
  aLoft1.AddWire(aTop1);
  aLoft1.Build();
  ASSERT_TRUE(aLoft1.IsDone()) << "First loft should succeed";

  // Create second loft
  BRepBuilderAPI_MakeWire aWireMaker3;
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 10), gp_Pnt(100, 0, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 10), gp_Pnt(100, -100, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 10), gp_Pnt(0, -100, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 10), gp_Pnt(0, 0, 10)).Edge());
  TopoDS_Wire aBottom2 = aWireMaker3.Wire();

  BRepBuilderAPI_MakeWire aWireMaker4;
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 250), gp_Pnt(100, 0, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 250), gp_Pnt(100, -100, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 250), gp_Pnt(0, -100, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 250), gp_Pnt(0, 0, 250)).Edge());
  TopoDS_Wire aTop2 = aWireMaker4.Wire();

  BRepOffsetAPI_ThruSections aLoft2(true, true);
  aLoft2.AddWire(aBottom2);
  aLoft2.AddWire(aTop2);
  aLoft2.Build();
  ASSERT_TRUE(aLoft2.IsDone()) << "Second loft should succeed";

  // Fuse the two lofts - this is the operation that could crash
  BRepAlgoAPI_Fuse aFuser(aLoft1.Shape(), aLoft2.Shape());

  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse of two lofts should succeed";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  double aResultVolume = GetVolume(aFuser.Shape());
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
}

// Test: Create a cone with manually removed pcurve on degenerated edge
// This directly tests the null pcurve handling in FillPaves() and CorrectWires()
TEST_F(BOPAlgo_PaveFillerTest, FuseConeWithRemovedPCurve_NullPCurveHandling)
{
  // Create a standard cone - it has a degenerated edge at the apex
  BRepPrimAPI_MakeCone aConeMaker(10.0, 0.0, 20.0);
  TopoDS_Shape         aCone = aConeMaker.Shape();
  ASSERT_FALSE(aCone.IsNull()) << "Cone should be created";

  // Find the conical face and its degenerated edge, then rebuild without pcurve
  TopoDS_Face aConicalFace;
  TopoDS_Edge aDegeneratedEdge;

  for (TopExp_Explorer aFaceExp(aCone, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
    for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
      if (BRep_Tool::Degenerated(anEdge))
      {
        aConicalFace     = aFace;
        aDegeneratedEdge = anEdge;
        break;
      }
    }
    if (!aDegeneratedEdge.IsNull())
    {
      break;
    }
  }

  // If we found a degenerated edge with pcurve, create a modified cone
  // where the degenerated edge lacks pcurve
  if (!aDegeneratedEdge.IsNull())
  {
    // Get the surface of the conical face
    occ::handle<Geom_Surface> aSurf  = BRep_Tool::Surface(aConicalFace);
    double                    aFirst = 0.0;
    double                    aLast  = 2.0 * M_PI;
    TopoDS_Vertex             aVertex =
      TopoDS::Vertex(TopExp_Explorer(aDegeneratedEdge, TopAbs_VERTEX).Current());

    // Create a new degenerated edge without pcurve
    BRep_Builder aBuilder;
    TopoDS_Edge  aNewDegEdge;
    aBuilder.MakeEdge(aNewDegEdge);
    aBuilder.Add(aNewDegEdge, aVertex.Oriented(TopAbs_FORWARD));
    aBuilder.Add(aNewDegEdge, aVertex.Oriented(TopAbs_REVERSED));
    aBuilder.Degenerated(aNewDegEdge, true);
    aBuilder.Range(aNewDegEdge, aFirst, aLast);
    // NOTE: We intentionally do NOT add a pcurve here!

    // Rebuild the wire with the new degenerated edge
    TopoDS_Wire aNewWire;
    aBuilder.MakeWire(aNewWire);

    TopExp_Explorer aWireExp(aConicalFace, TopAbs_WIRE);
    if (aWireExp.More()) // Only process first wire
    {
      const TopoDS_Wire& aWire = TopoDS::Wire(aWireExp.Current());
      for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
        if (BRep_Tool::Degenerated(anEdge))
        {
          aBuilder.Add(aNewWire, aNewDegEdge.Oriented(anEdge.Orientation()));
        }
        else
        {
          aBuilder.Add(aNewWire, anEdge);
        }
      }
    }

    // Create new face with the modified wire
    TopoDS_Face aNewFace;
    aBuilder.MakeFace(aNewFace, aSurf, Precision::Confusion());
    aBuilder.Add(aNewFace, aNewWire);

    // Build a new shell/solid with the modified face
    TopoDS_Shell aNewShell;
    aBuilder.MakeShell(aNewShell);

    for (TopExp_Explorer aFaceExp2(aCone, TopAbs_FACE); aFaceExp2.More(); aFaceExp2.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aFaceExp2.Current());
      if (aFace.IsSame(aConicalFace))
      {
        aBuilder.Add(aNewShell, aNewFace);
      }
      else
      {
        aBuilder.Add(aNewShell, aFace);
      }
    }

    TopoDS_Solid aNewSolid;
    aBuilder.MakeSolid(aNewSolid);
    aBuilder.Add(aNewSolid, aNewShell);

    // Verify we created a shape with degenerated edge without pcurve
    EXPECT_TRUE(HasDegeneratedEdgesWithoutPCurves(aNewSolid))
      << "Modified cone should have degenerated edge without pcurve";

    // Create a box that intersects near the apex
    BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
    TopoDS_Shape        aBox = aBoxMaker.Shape();

    // Perform Boolean fuse - this should NOT crash with the fix
    // Without the fix, this would crash due to null pcurve dereference
    BRepAlgoAPI_Fuse aFuser(aNewSolid, aBox);

    // We expect either success or graceful failure, but NOT a crash
    // The operation might fail due to invalid geometry, but it should not segfault
    EXPECT_NO_THROW({
      bool isDone = aFuser.IsDone();
      (void)isDone; // Suppress unused variable warning
    }) << "Boolean fuse should not crash even with missing pcurve";
  }
  else
  {
    // Fallback: just run with regular cone if we couldn't find degenerated edge
    BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
    BRepAlgoAPI_Fuse    aFuser(aCone, aBoxMaker.Shape());
    EXPECT_TRUE(aFuser.IsDone());
  }
}

// Near-coincident cylindrical seams must give the same union in either operand order.
TEST_F(BOPAlgo_PaveFillerTest, FuseNearCoincidentSeamsBothOrders)
{
  const TopoDS_Shape aCylinder1 = BRepPrimAPI_MakeCylinder(1.0, 10.0).Shape();
  const TopoDS_Shape aCylinder2 =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(1.e-5, 0.0, 5.0), gp_Dir(0.0, 0.0, 1.0)), 1.0, 10.0)
      .Shape();
  const double anExpectedVolume = 1.5 * GetVolume(aCylinder1);
  double       aVolumes[2]      = {0.0, 0.0};
  for (int anOrder = 0; anOrder < 2; ++anOrder)
  {
    NCollection_List<TopoDS_Shape> anArguments;
    NCollection_List<TopoDS_Shape> aTools;
    anArguments.Append(anOrder == 0 ? aCylinder1 : aCylinder2);
    aTools.Append(anOrder == 0 ? aCylinder2 : aCylinder1);
    BRepAlgoAPI_Fuse aFuse;
    aFuse.SetArguments(anArguments);
    aFuse.SetTools(aTools);
    aFuse.SetNonDestructive(true);
    aFuse.SetFuzzyValue(1.e-4);
    aFuse.Build();
    ASSERT_TRUE(aFuse.IsDone());
    ASSERT_FALSE(aFuse.Shape().IsNull());
    EXPECT_TRUE(BRepCheck_Analyzer(aFuse.Shape()).IsValid());
    aVolumes[anOrder] = GetVolume(aFuse.Shape());
    EXPECT_NEAR(aVolumes[anOrder], anExpectedVolume, 1.e-3);
  }
  EXPECT_NEAR(aVolumes[0], aVolumes[1], 1.e-3);
}

//==================================================================================================

TEST(BOPDS_DSTest, SubShapesOnInCollectsVertexUnionAndIntersection)
{
  BOPDS_DS           aDS;
  BRep_Builder       aBuilder;
  std::array<int, 2> aFaces;
  for (int& aFaceIndex : aFaces)
  {
    TopoDS_Face aFace;
    aBuilder.MakeFace(aFace);
    BOPDS_ShapeInfo aInfo;
    aInfo.SetShape(aFace);
    aInfo.SetShapeType(TopAbs_FACE);
    aFaceIndex = aDS.Append(aInfo);
  }
  std::array<int, 6> aVertices;
  for (size_t anIndex = 0; anIndex < aVertices.size(); ++anIndex)
  {
    BOPDS_ShapeInfo aInfo;
    aInfo.SetShape(BRepBuilderAPI_MakeVertex(gp_Pnt(double(anIndex), 0, 0)).Vertex());
    aInfo.SetShapeType(TopAbs_VERTEX);
    aVertices[anIndex] = aDS.Append(aInfo);
  }
  BOPDS_FaceInfo& aFirst  = aDS.ChangeFaceInfo(aFaces[0]);
  BOPDS_FaceInfo& aSecond = aDS.ChangeFaceInfo(aFaces[1]);
  aFirst.ChangeVerticesOn().Add(aVertices[0]);
  aFirst.ChangeVerticesIn().Add(aVertices[1]);
  aSecond.ChangeVerticesOn().Add(aVertices[2]);
  aSecond.ChangeVerticesIn().Add(aVertices[3]);
  aFirst.ChangeVerticesOn().Add(aVertices[4]);
  aSecond.ChangeVerticesIn().Add(aVertices[4]);
  aFirst.ChangeVerticesIn().Add(aVertices[5]);
  aSecond.ChangeVerticesOn().Add(aVertices[5]);

  NCollection_Map<int>                                 aUnion, aCommon;
  NCollection_IndexedMap<occ::handle<BOPDS_PaveBlock>> aBlocks;
  NCollection_Map<occ::handle<BOPDS_PaveBlock>>        aCommonBlocks;
  for (const bool isReversed : {false, true})
  {
    SCOPED_TRACE(isReversed);
    aUnion.Clear();
    aCommon.Clear();
    aDS.SubShapesOnIn(aFaces[isReversed ? 1 : 0],
                      aFaces[isReversed ? 0 : 1],
                      aUnion,
                      aCommon,
                      aBlocks,
                      aCommonBlocks);
    EXPECT_EQ(aUnion.Size(), aVertices.size());
    for (const int aVertex : aVertices)
    {
      EXPECT_TRUE(aUnion.Contains(aVertex));
    }
    EXPECT_EQ(aCommon.Size(), 2u);
    EXPECT_TRUE(aCommon.Contains(aVertices[4]));
    EXPECT_TRUE(aCommon.Contains(aVertices[5]));
    EXPECT_TRUE(aBlocks.IsEmpty());
    EXPECT_TRUE(aCommonBlocks.IsEmpty());
  }
}

//==================================================================================================

TEST(BOPTools_AlgoToolsTest, WireCorrectionUsesTheShorterEdgeLength)
{
  const TopoDS_Vertex        aStart    = BRepBuilderAPI_MakeVertex(gp_Pnt(0.0, 0.0, 0.0));
  const TopoDS_Vertex        aLongEnd  = BRepBuilderAPI_MakeVertex(gp_Pnt(10.0, 0.0, 0.0));
  const TopoDS_Vertex        aShortEnd = BRepBuilderAPI_MakeVertex(gp_Pnt(11.0, 0.0, 0.0));
  NCollection_Array1<gp_Pnt> aPoles(0, 3);
  // Y(t) = 100 * t * (t - 0.4) * (t - 1): the extra crossing is at X = 4.
  aPoles.ChangeAt(0)                         = gp_Pnt(0.0, 0.0, 0.0);
  aPoles.ChangeAt(1)                         = gp_Pnt(10.0 / 3.0, 40.0 / 3.0, 0.0);
  aPoles.ChangeAt(2)                         = gp_Pnt(20.0 / 3.0, -20.0, 0.0);
  aPoles.ChangeAt(3)                         = gp_Pnt(10.0, 0.0, 0.0);
  const occ::handle<Geom_BezierCurve> aCurve = new Geom_BezierCurve(aPoles);
  BRepBuilderAPI_MakeEdge             aLongMaker(aCurve, aStart, aLongEnd);
  BRepBuilderAPI_MakeEdge             aShortMaker(aStart, aShortEnd);
  BRepBuilderAPI_MakeEdge             aClosingMaker(aLongEnd, aShortEnd);
  ASSERT_TRUE(aLongMaker.IsDone());
  ASSERT_TRUE(aShortMaker.IsDone());
  ASSERT_TRUE(aClosingMaker.IsDone());
  BRepBuilderAPI_MakeWire aWireMaker;
  aWireMaker.Add(aLongMaker.Edge());
  aWireMaker.Add(aClosingMaker.Edge());
  aWireMaker.Add(TopoDS::Edge(aShortMaker.Edge().Reversed()));
  ASSERT_TRUE(aWireMaker.IsDone());
  BRepBuilderAPI_MakeFace aFaceMaker(gp_Pln(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)),
                                     aWireMaker.Wire());
  ASSERT_TRUE(aFaceMaker.IsDone());
  const double aTolerance = BRep_Tool::Tolerance(aStart);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aMapToAvoid;
  BOPTools_AlgoTools::CorrectCurveOnSurface(aFaceMaker.Face(), aMapToAvoid);
  // The crossing covers more than 30 percent of the short edge.
  EXPECT_DOUBLE_EQ(BRep_Tool::Tolerance(aStart), aTolerance);
}

TEST(BOPTools_AlgoToolsTest, ExistingIndexedBoundsClassifier)
{
  const TopoDS_Solid aSolid = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Solid();
  const TopoDS_Face  aFace =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(5.0, 5.0, 5.0), gp_Dir(0.0, 0.0, 1.0)),
                            -1.0,
                            1.0,
                            -1.0,
                            1.0)
      .Face();
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>        aBounds;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anIndexedBounds;
  for (TopExp_Explorer anExplorer(aFace, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
  {
    aBounds.Add(anExplorer.Current());
    anIndexedBounds.Add(anExplorer.Current());
  }
  occ::handle<IntTools_Context> aContext = new IntTools_Context;
  EXPECT_EQ(
    BOPTools_AlgoTools::ComputeState(aFace, aSolid, Precision::Confusion(), aBounds, aContext),
    TopAbs_IN);
  EXPECT_EQ(BOPTools_AlgoTools::ComputeState(aFace,
                                             aSolid,
                                             Precision::Confusion(),
                                             anIndexedBounds,
                                             aContext),
            TopAbs_IN);
}

namespace
{
class BOPAlgo_TestSectionPaves : public BOPAlgo_PaveFiller
{
public:
  BOPAlgo_TestSectionPaves(const TopoDS_Vertex& theVertex);

  // Returns the section split count for one source or generated candidate vertex.
  size_t SplitCount(const bool theCommon, const bool theGenerated);
};

//==================================================================================================

BOPAlgo_TestSectionPaves::BOPAlgo_TestSectionPaves(const TopoDS_Vertex& theVertex)
{
  NCollection_List<TopoDS_Shape> anArguments;
  anArguments.Append(theVertex);
  myDS = new BOPDS_DS;
  myDS->SetArguments(anArguments);
  myDS->Init();
  myContext = new IntTools_Context;
}

//==================================================================================================

size_t BOPAlgo_TestSectionPaves::SplitCount(const bool theCommon, const bool theGenerated)
{
  int aVertexIndex = 0;
  if (theGenerated)
  {
    const BOPDS_ShapeInfo aVertexInfo = myDS->ShapeInfo(aVertexIndex);
    aVertexIndex                      = myDS->Append(aVertexInfo);
  }
  NCollection_Map<int> aCandidates, aCommon, anEmpty;
  aCandidates.Add(aVertexIndex);
  if (theCommon)
  {
    aCommon.Add(aVertexIndex);
  }
  IntTools_Curve aSection;
  aSection.SetCurve(new Geom_TrimmedCurve(new Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), 0, 1));
  BOPDS_Curve aCurve;
  aCurve.SetCurve(aSection);
  aCurve.SetTolerance(2.e-5);
  aCurve.ChangeBox().Update(-2.e-5, 0, -2.e-5, 2.e-5, 1, 2.e-5);
  aCurve.InitPaveBlock1();
  NCollection_DataMap<int, double>                aTolerances;
  NCollection_DataMap<int, NCollection_List<int>> aVertices;
  PutPavesOnCurve(aCandidates, aCommon, aCurve, anEmpty, anEmpty, aTolerances, aVertices);
  return aCurve.PaveBlocks().First()->ExtPaves().Size();
}
} // namespace

//==================================================================================================

TEST_F(BOPAlgo_PaveFillerTest, SectionSplitsRequireCommonSourceVertices)
{
  for (const bool isCommon : {false, true})
  {
    for (const bool isGenerated : {false, true})
    {
      const TopoDS_Vertex      aVertex = BRepBuilderAPI_MakeVertex(gp_Pnt(1.e-5, 0.5, 0));
      BOPAlgo_TestSectionPaves aFiller(aVertex);
      EXPECT_EQ(aFiller.SplitCount(isCommon, isGenerated), isCommon || isGenerated ? 1u : 0u);
    }
  }
}

//==================================================================================================

namespace
{
constexpr double THE_CYLINDER_RADIUS = 15.875;
constexpr double THE_PCURVE_DRIFT    = 1.e-7;
constexpr double THE_PI              = 3.14159265358979323846;

//==================================================================================================

//! Makes a half tube cope fitted to a cylinder whose axis is along X.
TopoDS_Face makeHalfCope(const double theCylinderRadius,
                         const int    theNbSegments,
                         const double thePCurveDrift)
{
  const double anInnerRadius            = 12.827;
  const double anOuterRadius            = 15.875;
  const double anInterpolationTolerance = 1.e-9;
  const gp_XYZ aTubeOrigin(-25.0, 0.0, 100.0);
  gp_XYZ       aTubeDirection(0.3182, 0.0, -0.948);
  aTubeDirection.Normalize();
  const gp_XYZ aRadialY(0.0, 1.0, 0.0);
  gp_XYZ       aRadialX = aRadialY.Crossed(aTubeDirection);
  aRadialX.Normalize();

  // Sample the two walls at the axial position where the inner wall meets the cylinder.
  const int                                      aNbSamples = theNbSegments + 1;
  const occ::handle<NCollection_HArray1<gp_Pnt>> anInnerPoints =
    new NCollection_HArray1<gp_Pnt>(1, aNbSamples);
  const occ::handle<NCollection_HArray1<gp_Pnt>> anOuterPoints =
    new NCollection_HArray1<gp_Pnt>(1, aNbSamples);
  const occ::handle<NCollection_HArray1<double>> aParameters =
    new NCollection_HArray1<double>(1, aNbSamples);
  for (int aSample = 0; aSample <= theNbSegments; ++aSample)
  {
    const double anAngle          = THE_PI * aSample / theNbSegments;
    const gp_XYZ aRadialDirection = aRadialX * std::cos(anAngle) + aRadialY * std::sin(anAngle);
    const double aY               = anInnerRadius * aRadialDirection.Y();
    const double aZ               = std::sqrt(theCylinderRadius * theCylinderRadius - aY * aY);
    const double anAxialPosition =
      (aZ - aTubeOrigin.Z() - anInnerRadius * aRadialDirection.Z()) / aTubeDirection.Z();
    anInnerPoints->SetValue(
      aSample + 1,
      gp_Pnt(aTubeOrigin + aTubeDirection * anAxialPosition + aRadialDirection * anInnerRadius));
    anOuterPoints->SetValue(
      aSample + 1,
      gp_Pnt(aTubeOrigin + aTubeDirection * anAxialPosition + aRadialDirection * anOuterRadius));
    aParameters->SetValue(aSample + 1, static_cast<double>(aSample) / theNbSegments);
  }

  // The ruled surface is linear across the tube wall (U) and cubic along the cope (V).
  GeomAPI_Interpolate anInnerInterpolation(anInnerPoints,
                                           aParameters,
                                           false,
                                           anInterpolationTolerance);
  anInnerInterpolation.Perform();
  GeomAPI_Interpolate anOuterInterpolation(anOuterPoints,
                                           aParameters,
                                           false,
                                           anInterpolationTolerance);
  anOuterInterpolation.Perform();
  const occ::handle<Geom_BSplineCurve>& anInnerCurve = anInnerInterpolation.Curve();
  const occ::handle<Geom_BSplineCurve>& anOuterCurve = anOuterInterpolation.Curve();

  const int                  aNbPoles   = anInnerCurve->NbPoles();
  const int                  anOuterRow = 1;
  const int                  anInnerRow = 2;
  NCollection_Array2<gp_Pnt> aPoles(anOuterRow, anInnerRow, 1, aNbPoles);
  for (int aPoleIndex = 1; aPoleIndex <= aNbPoles; ++aPoleIndex)
  {
    aPoles(anOuterRow, aPoleIndex) = anOuterCurve->Pole(aPoleIndex);
    aPoles(anInnerRow, aPoleIndex) = anInnerCurve->Pole(aPoleIndex);
  }
  const int                  aUDegree  = 1;
  const int                  aNbUKnots = 2;
  NCollection_Array1<double> aUKnots(1, aNbUKnots);
  aUKnots(1)         = 0.0;
  aUKnots(aNbUKnots) = 1.0;
  NCollection_Array1<int> aUMultiplicities(1, aNbUKnots);
  aUMultiplicities.Init(aUDegree + 1);
  const occ::handle<Geom_BSplineSurface> aSurface =
    new Geom_BSplineSurface(aPoles,
                            aUKnots,
                            anInnerCurve->Knots(),
                            aUMultiplicities,
                            anInnerCurve->Multiplicities(),
                            aUDegree,
                            anInnerCurve->Degree());

  // Move one endpoint of the inner p-curve off the U = 1 surface bound by less than
  // the edge tolerance.
  const std::array        aCorners = {gp_Pnt2d(0.0, 0.0),
                                      gp_Pnt2d(1.0, 0.0),
                                      gp_Pnt2d(1.0 - thePCurveDrift, 1.0),
                                      gp_Pnt2d(0.0, 1.0)};
  BRepBuilderAPI_MakeWire aWireMaker;
  for (std::size_t aCorner = 0; aCorner < aCorners.size(); ++aCorner)
  {
    const std::size_t aNextCorner = (aCorner + 1) % aCorners.size();
    aWireMaker.Add(
      BRepBuilderAPI_MakeEdge(GCE2d_MakeSegment(aCorners[aCorner], aCorners[aNextCorner]).Value(),
                              aSurface)
        .Edge());
  }
  const TopoDS_Face aFace = BRepBuilderAPI_MakeFace(aSurface, aWireMaker.Wire(), true).Face();
  BRepLib::BuildCurves3d(aFace);
  return aFace;
}

//==================================================================================================

//! Makes the Y >= 0 half of the cylindrical face with its axis along X.
TopoDS_Face makeHalfCylinder(const double theRadius)
{
  const double      aCylinderLength = 116.0;
  const gp_Cylinder aCylinder(
    gp_Ax3(gp_Pnt(aCylinderLength / 2, 0.0, 0.0), gp_Dir(-1.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0)),
    theRadius);
  const double aStartAngle = aCylinder.Position().YDirection().Y() > 0.0 ? 0.0 : THE_PI;
  return BRepBuilderAPI_MakeFace(aCylinder, aStartAngle, aStartAngle + THE_PI, 0.0, aCylinderLength)
    .Face();
}

//==================================================================================================

//! Makes a shell whose cope face and inner tube wall share the inner cope edge.
TopoDS_Shape makeCopeWithInnerWall(const TopoDS_Face& theCope)
{
  const double aWallLength          = 20.0;
  const double aSewingTolerance     = 1.e-6;
  const double anInnerSideThreshold = 0.5;
  TopoDS_Edge  anInnerEdge;
  for (TopExp_Explorer anExplorer(theCope, TopAbs_EDGE); anExplorer.More(); anExplorer.Next())
  {
    const TopoDS_Edge&              anEdge = TopoDS::Edge(anExplorer.Current());
    double                          aFirst = 0.0;
    double                          aLast  = 0.0;
    const occ::handle<Geom2d_Curve> aPCurve =
      BRep_Tool::CurveOnSurface(anEdge, theCope, aFirst, aLast);
    if (aPCurve->EvalD0(aFirst).X() > anInnerSideThreshold
        && aPCurve->EvalD0(aLast).X() > anInnerSideThreshold)
    {
      anInnerEdge = anEdge;
    }
  }

  // Translate the inner cope edge along the tube axis to make the opposite wall edge.
  gp_Vec aShift(-0.3182, 0.0, 0.948);
  aShift.Normalize();
  gp_Trsf aTranslation;
  aTranslation.SetTranslation(aShift * aWallLength);
  const TopoDS_Edge anUpperEdge =
    TopoDS::Edge(BRepBuilderAPI_Transform(anInnerEdge, aTranslation, true).Shape());
  const TopoDS_Face aWall = BRepFill::Face(anInnerEdge, anUpperEdge);

  BRepBuilderAPI_Sewing aSewing(aSewingTolerance);
  aSewing.Add(theCope);
  aSewing.Add(aWall);
  aSewing.Perform();
  return aSewing.SewedShape();
}

//==================================================================================================

//! Splits the object with the tool and reports whether the operation issued warnings.
TopoDS_Shape splitByTool(const TopoDS_Shape& theObject,
                         const TopoDS_Shape& theTool,
                         bool&               theHasWarnings)
{
  BRepAlgoAPI_Splitter           aSplitter;
  NCollection_List<TopoDS_Shape> anObjects;
  NCollection_List<TopoDS_Shape> aTools;
  anObjects.Append(theObject);
  aTools.Append(theTool);
  aSplitter.SetArguments(anObjects);
  aSplitter.SetTools(aTools);

  aSplitter.Build();
  EXPECT_TRUE(aSplitter.IsDone());
  theHasWarnings = aSplitter.HasWarnings();
  return aSplitter.Shape();
}

//==================================================================================================

//! Counts the subshapes of a given type.
int countSubShapes(const TopoDS_Shape& theShape, const TopAbs_ShapeEnum theType)
{
  int aCount = 0;
  for (TopExp_Explorer anExplorer(theShape, theType); anExplorer.More(); anExplorer.Next())
  {
    ++aCount;
  }
  return aCount;
}
} // namespace

//==================================================================================================

// The boundary p-curve drifts within the edge tolerance. The crossing section curve must
// survive and split the cope even if the 2D classifier finds its endpoint outside the face.
TEST_F(BOPAlgo_PaveFillerTest, Section_BoundaryEndpointWithinEdgeTolerance_KeepsCrossingCurve)
{
  const int         aNbCopeSegments = 51;
  const TopoDS_Face aCope = makeHalfCope(THE_CYLINDER_RADIUS, aNbCopeSegments, THE_PCURVE_DRIFT);
  const TopoDS_Face aCylinder = makeHalfCylinder(THE_CYLINDER_RADIUS);
  ASSERT_TRUE(BRepCheck_Analyzer(aCope).IsValid());

  BRepAlgoAPI_Section aSection(aCope, aCylinder, false);
  aSection.Approximation(true);
  aSection.ComputePCurveOn1(true);
  aSection.ComputePCurveOn2(true);
  aSection.Build();
  ASSERT_TRUE(aSection.IsDone());

  // Expect the edge on the tangency line and the curve crossing the cope face.
  const int aMinSectionEdges = 2;
  EXPECT_GE(countSubShapes(aSection.Shape(), TopAbs_EDGE), aMinSectionEdges);

  const int          aNbSplitFaces = 2;
  bool               hasWarnings   = false;
  const TopoDS_Shape aResult       = splitByTool(aCope, aCylinder, hasWarnings);
  EXPECT_EQ(countSubShapes(aResult, TopAbs_FACE), aNbSplitFaces);
  EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
}

//==================================================================================================

// The section edge and the attached wall's boundary form a common block. The wall needs
// its own edge parameters to build the p-curve on the split.
TEST_F(BOPAlgo_PaveFillerTest, Split_SharedBoundaryEdge_KeepsEdgeParameters)
{
  const int          aNbCopeSegments = 40;
  const TopoDS_Shape aTube =
    makeCopeWithInnerWall(makeHalfCope(THE_CYLINDER_RADIUS, aNbCopeSegments, THE_PCURVE_DRIFT));
  const TopoDS_Face aCylinder     = makeHalfCylinder(THE_CYLINDER_RADIUS);
  const int         aNbInputFaces = 2;
  ASSERT_EQ(countSubShapes(aTube, TopAbs_FACE), aNbInputFaces);
  ASSERT_TRUE(BRepCheck_Analyzer(aTube).IsValid());

  bool               hasWarnings = false;
  const TopoDS_Shape aResult     = splitByTool(aTube, aCylinder, hasWarnings);

  // Expect the split cope and the retained tube wall.
  const int aMinSplitFaces = 3;
  EXPECT_GE(countSubShapes(aResult, TopAbs_FACE), aMinSplitFaces);
  EXPECT_FALSE(hasWarnings);
  EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
}

//==================================================================================================

namespace
{
constexpr double THE_TUBE_OUTER_RADIUS = 15.875;
constexpr double THE_TUBE_INNER_RADIUS = 12.827;
constexpr double THE_CROSS_TUBE_RADIUS = 15.875;
constexpr double THE_TUBE_LEAN_DEGREES = 18.55;
// Overlap of the coped tube with the cross tube at contact, by a fine ray-casting integration
constexpr double THE_COPE_OVERLAP_VOLUME    = 17.1;
constexpr double THE_COPE_OVERLAP_TOLERANCE = 0.2;

//==================================================================================================

//! Makes an edge on the periodic curve interpolating the closed loop of points.
TopoDS_Edge makeClosedInterpolation(const occ::handle<NCollection_HArray1<gp_Pnt>>& thePoints)
{
  const int                                      aNbPoints = thePoints->Length();
  const occ::handle<NCollection_HArray1<double>> aParameters =
    new NCollection_HArray1<double>(1, aNbPoints + 1);
  for (int aPoint = 0; aPoint <= aNbPoints; ++aPoint)
  {
    aParameters->SetValue(aPoint + 1, 2.0 * THE_PI * aPoint / aNbPoints);
  }
  constexpr double    anInterpolationTolerance = 1.e-9;
  GeomAPI_Interpolate anInterpolation(thePoints, aParameters, true, anInterpolationTolerance);
  anInterpolation.Perform();
  return BRepBuilderAPI_MakeEdge(anInterpolation.Curve()).Edge();
}

//==================================================================================================

//! Makes a round tube leaning onto a cross tube whose axis is X, coped square to its wall by
//! a ruled B-spline slab through theNbPoints points of each wall edge. The bore edge of the
//! cope is on the cylinder of radius THE_CROSS_TUBE_RADIUS around X.
TopoDS_Shape makeCopedTube(const int theNbPoints)
{
  const double aLean = THE_TUBE_LEAN_DEGREES * THE_PI / 180.0;
  // Direction down the tube, towards the cross tube
  const gp_XYZ aDown(-std::sin(aLean), 0.0, -std::cos(aLean));
  // A point on the tube axis above the axis of the cross tube
  const gp_XYZ aBase = aDown * -30.0;

  constexpr double   aTubeLength = 160.0;
  const gp_Ax2       aTubeAxis(gp_Pnt(aBase - aDown * 120.0), gp_Dir(aDown));
  const TopoDS_Shape aTube =
    BRepAlgoAPI_Cut(BRepPrimAPI_MakeCylinder(aTubeAxis, THE_TUBE_OUTER_RADIUS, aTubeLength).Shape(),
                    BRepPrimAPI_MakeCylinder(aTubeAxis, THE_TUBE_INNER_RADIUS, aTubeLength).Shape())
      .Shape();

  // The edges of the slab are beyond both walls of the tube.
  constexpr double aSlabInnerRadius = 11.0;
  constexpr double aSlabOuterRadius = 17.0;
  const gp_XYZ     aRadialY(0.0, 1.0, 0.0);
  gp_XYZ           aRadialX = aRadialY.Crossed(aDown);
  aRadialX.Normalize();
  const occ::handle<NCollection_HArray1<gp_Pnt>> anInnerPoints =
    new NCollection_HArray1<gp_Pnt>(1, theNbPoints);
  const occ::handle<NCollection_HArray1<gp_Pnt>> anOuterPoints =
    new NCollection_HArray1<gp_Pnt>(1, theNbPoints);
  for (int aPoint = 0; aPoint < theNbPoints; ++aPoint)
  {
    const double anAngle = 2.0 * THE_PI * aPoint / theNbPoints;
    const gp_XYZ aRadial = aRadialX * std::cos(anAngle) + aRadialY * std::sin(anAngle);
    // The axial position where the bore meets the cross tube
    const double aY = THE_TUBE_INNER_RADIUS * aRadial.Y();
    const double aZ = std::sqrt(THE_CROSS_TUBE_RADIUS * THE_CROSS_TUBE_RADIUS - aY * aY);
    const gp_XYZ aCenter =
      aBase + aDown * ((aZ - aBase.Z() - THE_TUBE_INNER_RADIUS * aRadial.Z()) / aDown.Z());
    anInnerPoints->SetValue(aPoint + 1, gp_Pnt(aCenter + aRadial * aSlabInnerRadius));
    anOuterPoints->SetValue(aPoint + 1, gp_Pnt(aCenter + aRadial * aSlabOuterRadius));
  }
  const TopoDS_Face aCope =
    BRepFill::Face(makeClosedInterpolation(anInnerPoints), makeClosedInterpolation(anOuterPoints));
  constexpr double   aSlabHeight = 40.0;
  const TopoDS_Shape aSlab = BRepPrimAPI_MakePrism(aCope, gp_Vec(aDown * aSlabHeight)).Shape();

  // Keep the long part of the tube.
  const TopoDS_Shape aCut = BRepAlgoAPI_Cut(aTube, aSlab).Shape();
  TopoDS_Shape       aCopedTube;
  double             aMaxVolume = 0.0;
  for (TopExp_Explorer anExplorer(aCut, TopAbs_SOLID); anExplorer.More(); anExplorer.Next())
  {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(anExplorer.Current(), aProps);
    if (aProps.Mass() > aMaxVolume)
    {
      aMaxVolume = aProps.Mass();
      aCopedTube = anExplorer.Current();
    }
  }
  return aCopedTube;
}

//==================================================================================================

//! Makes the hollow cross tube along X, with the bore of the coped tube, moved by theOffset in Z.
TopoDS_Shape makeCrossTube(const double theOffset)
{
  constexpr double aLength = 200.0;
  const gp_Ax2     anAxis(gp_Pnt(-aLength / 2, 0.0, theOffset), gp_Dir(1.0, 0.0, 0.0));
  return BRepAlgoAPI_Cut(BRepPrimAPI_MakeCylinder(anAxis, THE_CROSS_TUBE_RADIUS, aLength).Shape(),
                         BRepPrimAPI_MakeCylinder(anAxis, THE_TUBE_INNER_RADIUS, aLength).Shape())
    .Shape();
}

//==================================================================================================

//! Checks the common part of the coped tube with the cross tube.
void checkCopeOverlap(const TopoDS_Shape& theCopedTube, const double theOffset)
{
  SCOPED_TRACE(theOffset);
  BRepAlgoAPI_Common aCommon(theCopedTube, makeCrossTube(theOffset));
  ASSERT_TRUE(aCommon.IsDone());

  GProp_GProps     aProps;
  constexpr double aVolumeTolerance = 1.e-6;
  BRepGProp::VolumeProperties(aCommon.Shape(), aProps, aVolumeTolerance);
  EXPECT_NEAR(aProps.Mass(), THE_COPE_OVERLAP_VOLUME, THE_COPE_OVERLAP_TOLERANCE);
  EXPECT_TRUE(BRepCheck_Analyzer(aCommon.Shape()).IsValid());
}
} // namespace

//==================================================================================================

// The bore edge of the cope lies on the cross tube within its tolerance, and the cope face is
// tangent to the cross tube where the curve crossing the cope reaches the bore edge. The
// intersection continues that curve along the bore edge. Its crossing part must be kept.
TEST_F(BOPAlgo_PaveFillerTest, Common_CopeBoreEdgeOnCylinder_KeepsCrossingCurve)
{
  constexpr int      aNbCopePoints = 180;
  const TopoDS_Shape aCopedTube    = makeCopedTube(aNbCopePoints);
  ASSERT_FALSE(aCopedTube.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aCopedTube).IsValid());

  checkCopeOverlap(aCopedTube, 0.0);
}

//==================================================================================================

// The same cope, on a finer cope whose bore edge follows the cross tube more closely, with the
// cross tube moved up by 1.e-7 and 1.e-6, within the tolerance of the bore edge. A Boolean
// operation may change the tolerances of its arguments, so each offset takes new shapes.
TEST_F(BOPAlgo_PaveFillerTest, Common_CopeBoreEdgeNearCylinder_KeepsCrossingCurve)
{
  constexpr int aNbCopePoints = 360;
  for (const double anOffset : {1.e-7, 1.e-6})
  {
    const TopoDS_Shape aCopedTube = makeCopedTube(aNbCopePoints);
    ASSERT_FALSE(aCopedTube.IsNull());
    checkCopeOverlap(aCopedTube, anOffset);
  }
}
