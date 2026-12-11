import AppKit

guard CommandLine.arguments.count == 2 else {
    fputs("Usage: swift Icon.swift /path/to/Atlas.iconset\n", stderr)
    exit(2)
}
let folder = URL(fileURLWithPath: CommandLine.arguments[1], isDirectory: true)
try FileManager.default.createDirectory(at: folder, withIntermediateDirectories:true)
for points in [16,32,128,256,512] {
    for scale in [1,2] {
        let n = points * scale
        let rep = NSBitmapImageRep(bitmapDataPlanes:nil,pixelsWide:n,pixelsHigh:n,bitsPerSample:8,samplesPerPixel:4,hasAlpha:true,isPlanar:false,colorSpaceName:.deviceRGB,bytesPerRow:0,bitsPerPixel:0)!
        let ctx = NSGraphicsContext(bitmapImageRep:rep)!
        NSGraphicsContext.current=ctx
        let c = ctx.cgContext
        c.scaleBy(x:CGFloat(n)/1024,y:CGFloat(n)/1024)
        let bg=NSBezierPath(roundedRect:NSRect(x:67,y:67,width:890,height:890),xRadius:205,yRadius:205)
        let gradient=NSGradient(starting:NSColor(srgbRed:0.055,green:0.085,blue:0.16,alpha:1),ending:NSColor(srgbRed:0.10,green:0.28,blue:0.35,alpha:1))!
        gradient.draw(in:bg,angle:60)
        let edge = NSColor(srgbRed:0.44,green:0.96,blue:0.88,alpha:1)
        edge.setStroke()
        let ring=NSBezierPath(ovalIn:NSRect(x:235,y:235,width:554,height:554))
        ring.lineWidth=40
        ring.stroke()
        c.translateBy(x:512,y:512)
        c.setStrokeColor(edge.cgColor)
        c.setLineCap(.round)
        for _ in 0..<4 {
            c.setLineWidth(38)
            c.move(to:CGPoint(x:0,y:195)); c.addLine(to:CGPoint(x:0,y:351)); c.strokePath()
            c.rotate(by:.pi/2)
        }
        let star=NSBezierPath()
        star.move(to:.init(x:0,y:164))
        for _ in 0..<4 {
            star.curve(to:.init(x:164,y:0),controlPoint1:.init(x:23,y:39),controlPoint2:.init(x:39,y:23))
            let t=AffineTransform(rotationByDegrees:90)
            star.transform(using:t)
        }
        star.close()
        NSColor(srgbRed:1,green:0.78,blue:0.45,alpha:1).setFill()
        star.fill()
        for (x,y,r) in [(-290,258,18),(240,314,12),(315,-240,19),(-303,-274,9)] {
            NSColor.white.setFill()
            NSBezierPath(ovalIn:NSRect(x:x-r,y:y-r,width:2*r,height:2*r)).fill()
        }
        NSGraphicsContext.current=nil
        let name="icon_\(points)x\(points)"+(scale==2 ? "@2x" : "")+".png"
        try rep.representation(using:.png,properties:[:])!.write(to:folder.appendingPathComponent(name))
    }
}
