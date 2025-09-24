resize <- function(A, factor, approach = "averaging") {
  if(approach == "averaging") {
    N <- nrow(A)
    M <- ncol(A)
    
    rows <- seq(1,N,factor)
    cols <- seq(1,M,factor)
    
    Adown <- c()
    for(i in 2:length(rows)) {
      curRow <- rows[i-1]:(rows[i]-1)
      newCol <- c()
      for(j in 2:length(cols)) {
        curCol <- cols[j-1]:(cols[j]-1)
        newCol <- rbind(newCol, mean(A[curRow,curCol]))
      }
      Adown <- cbind(Adown,newCol)
    }
    
    return(t(Adown))
  }
}