useRandomFields = function() {
  # false if the RandomFields package shouldnt be used
  requireNamespace("RandomFields", quietly = TRUE) &
    all(options()$useRandomFields)
}

# Do not define RMmodel or GridTopology here. RandomFields owns those
# classes, and a second definition makes methods::new("RMmodel") build
# objects RandomFields will not accept.

setGeneric('RFsimulate', function(
    model,x, data=NULL, 
    err.model=NULL, n=1, ...) 
    standardGeneric("RFsimulate")
)


# Simulate with RandomFields and return a SpatRaster, or a data.frame of
# values with one column per realisation for a SpatVector.
RFsimulateRandomFields = function(model, x, data = NULL,
    err.model = NULL, n = 1, ...) {
  model = modelRandomFields(model)
  if (!is.null(err.model) && is.numeric(err.model))
    err.model = RandomFields::RMnugget(var = as.numeric(err.model))

  args = list(...)
  args$model = model
  args$n = n
  if (!is.null(data))
    args$data = data
  if (!is.null(err.model))
    args$err.model = err.model

  if (inherits(x, "SpatRaster")) {
    args$x = x
    # spConform=TRUE asks RandomFields to build a SpatRaster. That path
    # fails for n>1 (values matrix does not match the raster). The bare
    # array is [x, y, sim], with y index 1 at the south; terra rows start
    # at the north.
    args$spConform = FALSE
    res = do.call(RandomFields::RFsimulate, args)
    if (length(dim(res)) == 2L)
      res = array(res, dim = c(dim(res), 1L))
    nsim = dim(res)[3]
    yrev = rev(seq_len(dim(res)[2]))
    vals = matrix(NA_real_, nrow = ncell(x), ncol = nsim)
    for (k in seq_len(nsim))
      vals[, k] = as.vector(res[, yrev, k])
    return(rast(x, nlyrs = nsim, vals = vals))
  }

  if (inherits(x, "SpatVector")) {
    coords = crds(x)
    args$x = coords[, 1]
    if (ncol(coords) > 1)
      args$y = coords[, 2]
    args$grid = FALSE
    args$spConform = FALSE
    res = do.call(RandomFields::RFsimulate, args)
    res = matrix(as.numeric(res), ncol = n)
    colnames(res) = paste("sim", seq_len(n), sep = "")
    return(as.data.frame(res))
  }

  stop("RandomFields simulation is only implemented for SpatRaster and SpatVector")
}

# Methods for RandomFields' own RMmodel class. Registered only when that
# class already exists, so this package never defines a competing one.
if (requireNamespace("RandomFields", quietly = TRUE) &&
    methods::isClass("RMmodel")) {
  setMethod("RFsimulate",
    signature(model = "RMmodel", x = "SpatRaster"),
    function(model, x, data = NULL, err.model = NULL, n = 1, ...) {
      RFsimulateRandomFields(model, x, data = data,
        err.model = err.model, n = n, ...)
    }
  )
  setMethod("RFsimulate",
    signature(model = "RMmodel", x = "SpatVector"),
    function(model, x, data = NULL, err.model = NULL, n = 1, ...) {
      sims = RFsimulateRandomFields(model, x, data = data,
        err.model = err.model, n = n, ...)
      res = deepcopy(x)
      terra::values(res) = sims
      res
    }
  )
}


setMethod("RFsimulate", 
  signature(model="numeric", x="SpatVector"), 
  function(model, x,  data = NULL, 
    err.model=NULL, n = 1, ...)  {
    
    if (useRandomFields()) {
      theSim = try(
        RFsimulateRandomFields(
          model, x, data = data, err.model = err.model, n = n, ...
        ),
        silent = TRUE
      )
      if (inherits(theSim, "try-error") || is.null(theSim)) {
        warning("error in RandomFields")
        theSim = as.data.frame(matrix(NA_real_, length(x), n))
      }
      names(theSim) = paste("sim", seq_len(ncol(theSim)), sep = "")

    } else { #RandomFields not available
      model = fillParam(model)
      model['nugget']=0
      if(!is.null(data)) {
        theCov = matern(x, param=model)
        #covd = matern(data, param=model)
        #if(!is.null(err.model))
        #	diag(covd) = diag(covd) + err.model
        #Linv = solve(chol(covd))
        paramForData = model
        if(!is.null(err.model))
          paramForData['nugget']=as.numeric(err.model)
        Linv = matern(data, param=paramForData,
          type='inverseCholesky')
        covpreddata = matern(x, y=data, param=model)
        xcov =  tcrossprod( covpreddata,Linv)
        theCov  =theCov - tcrossprod(xcov)
        theChol = chol(theCov)
      } else {
        theChol = matern(x, param=model, type='cholesky')
      }
      theRandom = matrix(
        rnorm(n*nrow(theChol)), 
        nrow=nrow(theChol), ncol=n)
      theSim = theChol %*% theRandom
      if(!is.null(data)) {
        LinvData = Linv %*% data.frame(data)[,1]
        LinvDataCov0  = xcov %*% LinvData
        theSim = theSim + LinvDataCov0
      }
      theSim = as.data.frame(as.matrix(theSim))
      names(theSim) = paste("sim", 1:n,sep="")
    } # end no RandomFields	
    
    
    
    if(n==1){
      names(theSim) = gsub("1$", "", names(theSim)) 
    }
    
    res = deepcopy(x)
    terra::values(res) = theSim
    res
  }
)

setMethod("RFsimulate", 
  signature(model="numeric", 
    x="SpatRaster"), 
  function(model, x, data = NULL, 
    err.model=NULL, n = 1, ...)  {
    if (useRandomFields()) { 
      theSim = try(
        RFsimulateRandomFields(
          model, x, data = data, err.model = err.model, n = n, ...
        ),
        silent = TRUE
      )
      if (inherits(theSim, "try-error") || is.null(theSim)) {
        warning("error in RandomFields")
        theSim = as.data.frame(matrix(NA_real_, ncell(x), n))
      } else {
        theSim = as.data.frame(values(theSim))
      }
      names(theSim) = paste("sim", seq_len(ncol(theSim)), sep = "")
    } else { #RandomFields not available
      modelFull = fillParam(model)
      res2 = rast(x)
      if(ncell(res2) > 5000) {
        message("install the RandomFields package for faster simulations")
      }
      if(n>1) {
        res2 = rast(res2, nlyrs=n)
      }
      
      theRandom = matrix(
        rnorm(n*ncell(res2)), 
        nrow=ncell(res2), 
        ncol=n)
      
      if(!is.null(data)) {
        #covd = matern(data, param=model)
        #if(!is.null(err.model))
        #	diag(covd) = diag(covd) + err.model
        #Linv = solve(chol(covd))
#        paramForData = model
#        if(!is.null(err.model))
#          theCov = matern(res2, param=model)
        
        paramForData = fillParam(model)
        if(!is.null(err.model))
          paramForData['nugget']=as.numeric(err.model)
        
        
        #covd = matern(data, param=model)
        
        #if(!is.null(err.model))
        # diag(covd) = diag(covd) + err.model
        #Linv = solve(chol(covd))
        
        # do all this in C?
        
        
        xRaster = rast(x)
        
        resC = .C(
          C_maternRaster, #"maternRasterConditional",
          # raster
          as.double(xmin(xRaster)), 
            as.double(res(xRaster)[1]), 
            as.integer(ncol(xRaster)), 
            # raster y
            as.double(ymax(xRaster)), 
            as.double(res(xRaster)[2]), 
            as.integer(nrow(xRaster)),

            # conditional covariance matrix
            result=as.double(matrix(0, ncell(xRaster), ncell(xRaster))),
            # parameters
            as.double(modelFull["range"]),
            as.double(modelFull["shape"]),
            as.double(modelFull["variance"]),
            as.double(modelFull["anisoRatio"]),
            as.double(modelFull["anisoAngleRadians"]),
            as.integer(1)
          )
        
        theCov =  new("dpoMatrix", 
          Dim = as.integer(rep(ncell(xRaster),2)), 
          uplo="L",
          x=resC$result)
        
        Linv = matern(data, param=paramForData, type='inverseCholesky')
        covpreddata = matern(res2, y=data, param=model)
        xcov =  tcrossprod(covpreddata,Linv)
        xcov2 = tcrossprod(xcov)

        theCov  =theCov - xcov2
        theChol = chol(theCov)
        
      } else { # not conditional simulation
        theChol = matern(res2, param=model,
          type='cholesky')
        # do the multiplication with random normals in C?
      }
      
      theSim = crossprod(theChol , theRandom)
      
      if(!is.null(data)) {
        # bug here?
        LinvData = Linv %*% data.frame(data)[,1]
        LinvDataCov1 = xcov %*% LinvData
        theSim = theSim + matrix(LinvDataCov1, nrow(theSim), ncol(theSim))

      }
      theSim = as.data.frame(as.matrix(theSim))
      
      names(theSim) = paste("sim", 1:ncol(theSim),sep="")
    }
    
    if(n==1){
      names(theSim) = gsub("1$", "", names(theSim)) 
    }
    
    
    result = rast(x, nlyrs = ncol(theSim), vals = theSim, 
      names = colnames(theSim))
  }
)

setMethod("RFsimulate", 
  signature("matrix", "SpatRaster"),
  function(model, x, data=NULL, 
    err.model=NULL, n = nrow(model), ...)  {
    
    if(is.null(rownames(model)))
      rownames(model) = paste("par", 1:nrow(model),sep="") 
    Siter = round(seq(1,nrow(model), len=n))
    
    if(!is.null(data)) {
      if(!any(class(data)== "SpatVector"))
        warning("data should be a SpatVector")
      # check data variables
      if(ncol(data) == 1) {
        data = data[,rep(1,max(Siter))]
        
      } else if(ncol(data) > 1) {
        # if there's more than one, assume we're interested in the first one
        
        if(ncol(data)!= nrow(model)){
          warning("number of columnns in data should be either 1 or equal to number of rows of model")
        }
      }
    } else {
      # do something so data[,D] doesn't break
      data = NULL
    }
    if(!is.null(err.model)) {
      if(is.numeric(err.model)){
        if(length(err.model)==1) {
          err.model = rep(err.model, length(Siter))
        } else if(length(err.model)!=nrow(model)){
          warning("number of values in err.model should be either 1 or equal to number of rows of model")
        }
      }
    } else {
      err.model= NULL
    }
    
    
    result = NULL
    
    for(D in rev(Siter)) {
      resultHere = 	callGeneric(
        model=model[D,], 
        x=x, 
        data= data[,D], 
        err.model=err.model[D], 
        n=1,
        ...)
      result = c( 
        resultHere,result
      )
    }
    
    if(n>1) {
      names(result) = paste('sim', 1:n, sep='')
    } else {
      names(result) = 'sim'
    }
    result
  }
)





setMethod("RFsimulate", 
  signature("data.frame", "ANY"),
  function(model, x, data=NULL, 
    err.model=NULL, n = nrow(model), ...)  {
    
    model = as(model, "matrix")
    
    callGeneric() 
#				model, x, 
#				data=data,	err.model= err.model,
#				n=n  , ... 
#		)
  }
)

setMethod("RFsimulate", 
  signature("matrix", "SpatVector"),
  function(model, x,  data=NULL, 
    err.model=NULL, n = nrow(model), ...)  {
    
    if(is.null(rownames(model)))
      rownames(model) = paste("par", 1:nrow(model),sep="") 
    
    Siter = round(seq(from=1, to=nrow(model), len=n))
    
    if(!is.null(data)) {
      if(!any(class(data)== "SpatVector"))
        warning("data should be a SpatVector")
      # check data variables
      if(ncol(data) == 1) {
        data = data[,rep(1,max(Siter))]
        
      } else if(ncol(data) > 1) {
        # if there's more than one, assume we're interested in the first one
        
        if(ncol(data)!= nrow(model)){
          warning("number of columnns in data should be either 1 or equal to number of rows of model")
        }
        
      }
    } else {
      # do something so data[,D] doesn't break
      data = NULL
    }
    if(!is.null(err.model)) {
      if(is.numeric(err.model)){
        if(length(err.model)==1) {
          err.model = rep(err.model, length(Siter))
        } else if(length(err.model)==nrow(model)){
          err.model = err.model[Siter]
        } else {
          warning("number of values in err.model should be either 1 or equal to number of rows of model")
        }
      }
    } else {
      err.model= NULL
    }
    
    result = NULL
    
    for(D in rev(Siter)) {
      
      resHere = callGeneric(
        model=model[D,], 
        x, data= data[,D], 
        err.model= err.model[D], n=1, ...)
      
      result = cbind(
        values(resHere)[,'sim'],
        result
      )
    }
    
    if(n>1)
      colnames(result) = paste('sim', 1:n, sep='')
    
    values(resHere)	= as.data.frame(result)
    
    resHere
  }
)


